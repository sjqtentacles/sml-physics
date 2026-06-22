(* physics.sml

   Implementation of PHYSICS on top of Glm.Vec2.  Pure and basis-only beyond
   the vendored sml-glm; every quantity is a `real` and the steppers never
   mutate shared state. *)

structure Physics :> PHYSICS =
struct
  structure V = struct
    type t = Glm.Vec2.t
    val v        = Glm.Vec2.v
    val x        = Glm.Vec2.x
    val y        = Glm.Vec2.y
    val zero     = Glm.Vec2.zero
    val add      = Glm.Vec2.add
    val sub      = Glm.Vec2.sub
    val scale    = Glm.Vec2.scale
    val dot      = Glm.Vec2.dot
    val length   = Glm.Vec2.length
    val lengthSq = Glm.Vec2.lengthSq
  end

  type pstate = { pos : V.t, vel : V.t }
  type field = V.t -> V.t

  fun explicitEuler a dt { pos, vel } =
    let
      val acc = a pos
      val pos' = V.add (pos, V.scale (dt, vel))
      val vel' = V.add (vel, V.scale (dt, acc))
    in { pos = pos', vel = vel' } end

  fun semiImplicitEuler a dt { pos, vel } =
    let
      val acc = a pos
      val vel' = V.add (vel, V.scale (dt, acc))
      val pos' = V.add (pos, V.scale (dt, vel'))
    in { pos = pos', vel = vel' } end

  fun leapfrog a dt { pos, vel } =
    let
      val a0 = a pos
      val pos' = V.add (V.add (pos, V.scale (dt, vel)),
                        V.scale (0.5 * dt * dt, a0))
      val a1 = a pos'
      val vel' = V.add (vel, V.scale (0.5 * dt, V.add (a0, a1)))
    in { pos = pos', vel = vel' } end

  fun stepN stepFn n s =
    if n <= 0 then s else stepN stepFn (n - 1) (stepFn s)

  fun trajectory stepFn n s0 =
    let
      fun go (0, s, acc) = List.rev (s :: acc)
        | go (k, s, acc) = go (k - 1, stepFn s, s :: acc)
    in go (n, s0, []) end

  type vstate = { prev : V.t, cur : V.t }

  fun verlet a dt { prev, cur } =
    let
      val acc = a cur
      val next = V.add (V.sub (V.scale (2.0, cur), prev),
                        V.scale (dt * dt, acc))
    in { prev = cur, cur = next } end

  fun verletN a dt n s =
    if n <= 0 then s else verletN a dt (n - 1) (verlet a dt s)

  fun verletVel dt { prev, cur } =
    V.scale (1.0 / (2.0 * dt), V.sub (cur, prev))

  fun kinetic m vel = 0.5 * m * V.lengthSq vel

  fun momentum pairs =
    List.foldl (fn ((m, vel), acc) => V.add (acc, V.scale (m, vel))) V.zero pairs

  fun projectilePos { v0, angle, g } t =
    V.v ( v0 * Math.cos angle * t
        , v0 * Math.sin angle * t - 0.5 * g * t * t )

  fun projectileRange { v0, angle, g } =
    v0 * v0 * Math.sin (2.0 * angle) / g

  fun projectileApex { v0, angle, g } =
    let val s = Math.sin angle in v0 * v0 * s * s / (2.0 * g) end

  fun projectileTime { v0, angle, g } =
    2.0 * v0 * Math.sin angle / g

  fun freeFallY { y0, v0, g } t = y0 + v0 * t - 0.5 * g * t * t

  type body = { pos : V.t, vel : V.t, mass : real }

  type world =
    { bodies      : body list
    , gravity     : V.t
    , floor       : real option
    , restitution : real
    , dt          : real }

  fun stepBody (gravity, floor, restitution, dt) { pos, vel, mass } =
    let
      (* semi-implicit Euler under constant gravity (mass-independent accel) *)
      val vel1 = V.add (vel, V.scale (dt, gravity))
      val pos1 = V.add (pos, V.scale (dt, vel1))
      val (pos2, vel2) =
        case floor of
          NONE => (pos1, vel1)
        | SOME yf =>
            if V.y pos1 < yf
            then ( V.v (V.x pos1, yf)
                 , V.v (V.x vel1, ~restitution * V.y vel1) )
            else (pos1, vel1)
    in { pos = pos2, vel = vel2, mass = mass } end

  fun step { bodies, gravity, floor, restitution, dt } =
    { bodies = List.map (stepBody (gravity, floor, restitution, dt)) bodies
    , gravity = gravity, floor = floor, restitution = restitution, dt = dt }

  fun stepN' n w = if n <= 0 then w else stepN' (n - 1) (step w)

  fun worldKinetic ({ bodies, ... } : world) =
    List.foldl (fn ({ vel, mass, pos = _ }, acc) => acc + kinetic mass vel)
      0.0 bodies

  fun worldMomentum ({ bodies, ... } : world) =
    momentum (List.map (fn { vel, mass, pos = _ } => (mass, vel)) bodies)
end
