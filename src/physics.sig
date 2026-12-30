(* physics.sig

   2D rigid-body and particle physics in pure Standard ML, built on the
   `Glm.Vec2` 2D vector type from sml-glm.

   The library has two layers:

     - Single-particle symplectic integrators for a point mass moving under an
       acceleration field a(x) (e.g. constant gravity, a linear spring).  Four
       fixed-step steppers are provided: explicit (forward) Euler, semi-implicit
       (symplectic) Euler, velocity Verlet (leapfrog), and Stoermer (position)
       Verlet.  The symplectic methods conserve the energy of a harmonic
       oscillator to a tight bound over many steps, whereas explicit Euler
       drifts; the test-suite pins this contrast.

     - A small 2D rigid-body `world`: a list of bodies (position, velocity,
       mass) integrated under a constant gravitational acceleration with an
       optional floor constraint (a horizontal plane the bodies bounce off with
       a configurable restitution).  `step : world -> world` is pure.

   There are also closed-form projectile / free-fall helpers used both as
   reference vectors and to render the demo trajectory.

   Everything is pure and deterministic: no FFI, randomness, or wall-clock, so
   results are byte-identical across MLton and Poly/ML.  All comparisons in the
   test-suite go through an explicit epsilon. *)

signature PHYSICS =
sig
  structure V : sig
    type t
    val v        : real * real -> t
    val x        : t -> real
    val y        : t -> real
    val zero     : t
    val add      : t * t -> t
    val sub      : t * t -> t
    val scale    : real * t -> t
    val dot      : t * t -> real
    val length   : t -> real
    val lengthSq : t -> real
  end

  (* Phase state of a point particle: position and velocity. *)
  type pstate = { pos : V.t, vel : V.t }

  (* An acceleration field a(x): given a position it returns the acceleration.
     Constant gravity is `fn _ => g`; a linear spring about the origin with
     stiffness k and mass m is `fn x => V.scale (~k / m, x)`. *)
  type field = V.t -> V.t

  (* --- single-particle fixed-step integrators (one step of size dt) --- *)

  (* Forward (explicit) Euler: x' = x + v dt; v' = v + a(x) dt.  First order and
     NOT symplectic -- the energy of an oscillator grows without bound. *)
  val explicitEuler   : field -> real -> pstate -> pstate

  (* Semi-implicit (symplectic) Euler: v' = v + a(x) dt; x' = x + v' dt.
     First-order but symplectic, so oscillator energy stays bounded. *)
  val semiImplicitEuler : field -> real -> pstate -> pstate

  (* Velocity Verlet (a.k.a. leapfrog): second-order and symplectic.
       x' = x + v dt + 1/2 a(x) dt^2
       v' = v + 1/2 (a(x) + a(x')) dt *)
  val leapfrog        : field -> real -> pstate -> pstate

  (* Iterate a one-step stepper n times, returning the final state. *)
  val stepN : (pstate -> pstate) -> int -> pstate -> pstate

  (* Iterate a stepper n times, returning the trajectory of n+1 states
     (initial state first).  When n <= 0 the list is just the initial state. *)
  val trajectory : (pstate -> pstate) -> int -> pstate -> pstate list

  (* --- Stoermer (position) Verlet --- needs the previous position --- *)
  type vstate = { prev : V.t, cur : V.t }

  (* One position-Verlet step: xNext = 2 x - xPrev + a(x) dt^2.  The returned
     state carries (prev := cur, cur := xNext). *)
  val verlet  : field -> real -> vstate -> vstate
  val verletN : field -> real -> int -> vstate -> vstate
  (* (cur - prev) / dt: the velocity at the midpoint of the two samples, i.e.
     half a step before `cur`.  Exact there for constant acceleration. *)
  val verletVel : real -> vstate -> V.t

  (* --- energy helpers --- *)

  (* Kinetic energy 1/2 m |v|^2. *)
  val kinetic : real -> V.t -> real
  (* Total momentum (m v summed) of a list of (mass, velocity) pairs. *)
  val momentum : (real * V.t) list -> V.t

  (* --- closed-form projectile / free fall (reference + demo) --- *)

  (* Position of a projectile launched from the origin with speed v0 at `angle`
     radians above the horizontal, under downward gravity g, at time t:
       ( v0 cos angle * t , v0 sin angle * t - 1/2 g t^2 ). *)
  val projectilePos : { v0 : real, angle : real, g : real } -> real -> V.t
  (* Horizontal range v0^2 sin(2 angle) / g (returns to launch height). *)
  val projectileRange  : { v0 : real, angle : real, g : real } -> real
  (* Maximum height v0^2 sin^2(angle) / (2 g). *)
  val projectileApex   : { v0 : real, angle : real, g : real } -> real
  (* Time of flight 2 v0 sin(angle) / g. *)
  val projectileTime   : { v0 : real, angle : real, g : real } -> real

  (* Free-fall height y(t) = y0 + v0 t - 1/2 g t^2. *)
  val freeFallY : { y0 : real, v0 : real, g : real } -> real -> real

  (* --- 2D rigid-body world --- *)

  type body = { pos : V.t, vel : V.t, mass : real }

  (* A world of bodies under a constant gravitational acceleration, advanced by
     a fixed timestep `dt` with semi-implicit Euler.  `floor`, when SOME yf,
     adds a horizontal plane at height yf.  A body that would drop below it
     bounces at the moment of impact inside the step, its vertical speed scaled
     by `restitution` (0 = perfectly inelastic, 1 = elastic: no height is
     lost), and flies on for the rest of the step.  Once a rebound would last
     no longer than one step the body comes to rest: y = yf, vertical velocity
     0.  A body that starts below the floor is moved up to it. *)
  type world =
    { bodies      : body list
    , gravity     : V.t
    , floor       : real option
    , restitution : real
    , dt          : real }

  (* Advance the world by one timestep.  Pure: returns a new world. *)
  val step  : world -> world
  val stepN' : int -> world -> world

  (* Total kinetic energy / momentum of all bodies in a world. *)
  val worldKinetic  : world -> real
  val worldMomentum : world -> V.t
end
