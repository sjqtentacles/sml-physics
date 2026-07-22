# sml-physics

[![CI](https://github.com/sjqtentacles/sml-physics/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-physics/actions/workflows/ci.yml)

2D rigid-body and particle physics in pure Standard ML — symplectic
integrators (explicit Euler, semi-implicit/symplectic Euler, velocity Verlet /
leapfrog, and Störmer position Verlet), closed-form projectile / free-fall
helpers, and a small 2D rigid-body `world` (bodies under constant gravity with
an optional bouncing floor). Built on
[`sml-glm`](https://github.com/sjqtentacles/sml-glm) for the `Vec2` 2D vector
type. No FFI, no external dependencies, and **deterministic**, byte-identically
under both [MLton](http://mlton.org/) and [Poly/ML](https://www.polyml.org/).

## Status

- 29 assertions, green on MLton and Poly/ML (byte-identical pass count).
- Basis-library + vendored `sml-glm` only; deterministic across compilers.
- Vendors `sml-glm` (Layout B), so the repo builds standalone.

## Install

With [`smlpkg`](https://github.com/diku-dk/smlpkg):

```
smlpkg add github.com/sjqtentacles/sml-physics
smlpkg sync
```

Include the MLB from your own (it pulls in the vendored `sml-glm`):

```
local
  $(SML_LIB)/basis/basis.mlb
  lib/github.com/sjqtentacles/sml-physics/... (via smlpkg)
in
  ...
end
```

This brings `structure Physics` (and the vendored `Glm`) into scope.

## Quick start

```sml
structure V = Physics.V

(* a point mass under a linear spring a(x) = -x, integrated symplectically *)
val spring = fn x => V.scale (~1.0, x)
val s0 = { pos = V.v (1.0, 0.0), vel = V.v (0.0, 0.0) }
val s1 = Physics.leapfrog spring 0.01 s0          (* one velocity-Verlet step *)
val sN = Physics.stepN (Physics.leapfrog spring 0.01) 1000 s0

(* closed-form projectile: 45 deg launch has range v0^2 / g *)
val r = Physics.projectileRange { v0 = 20.0, angle = Math.pi/4.0, g = 9.8 }
val p = Physics.projectilePos  { v0 = 20.0, angle = Math.pi/4.0, g = 9.8 } 1.0

(* a 2D rigid-body world: a ball dropped onto a bouncing floor *)
val world =
  { bodies = [ { pos = V.v (0.0, 10.0), vel = V.v (0.0, 0.0), mass = 1.0 } ]
  , gravity = V.v (0.0, ~9.8)
  , floor = SOME 0.0, restitution = 0.6, dt = 0.01 }
val world' = Physics.step world                   (* pure: world -> world *)
val later  = Physics.stepN' 300 world
```

## API (`signature PHYSICS`)

```sml
structure V : sig          (* a thin view over Glm.Vec2 *)
  type t
  val v : real * real -> t   val x : t -> real   val y : t -> real
  val zero : t
  val add : t * t -> t       val sub : t * t -> t
  val scale : real * t -> t  val dot : t * t -> real
  val length : t -> real     val lengthSq : t -> real
end

type pstate = { pos : V.t, vel : V.t }
type field  = V.t -> V.t      (* an acceleration field a(x) *)

(* single-particle fixed-step integrators (one step of size dt) *)
val explicitEuler     : field -> real -> pstate -> pstate   (* drifts *)
val semiImplicitEuler : field -> real -> pstate -> pstate   (* symplectic *)
val leapfrog          : field -> real -> pstate -> pstate   (* velocity Verlet *)
val stepN      : (pstate -> pstate) -> int -> pstate -> pstate
val trajectory : (pstate -> pstate) -> int -> pstate -> pstate list

(* Störmer (position) Verlet, threading the previous position *)
type vstate = { prev : V.t, cur : V.t }
val verlet    : field -> real -> vstate -> vstate
val verletN   : field -> real -> int -> vstate -> vstate
val verletVel : real -> vstate -> V.t

(* energy / momentum helpers *)
val kinetic  : real -> V.t -> real
val momentum : (real * V.t) list -> V.t

(* closed-form projectile / free fall *)
val projectilePos    : { v0 : real, angle : real, g : real } -> real -> V.t
val projectileRange  : { v0 : real, angle : real, g : real } -> real
val projectileApex   : { v0 : real, angle : real, g : real } -> real
val projectileTime   : { v0 : real, angle : real, g : real } -> real
val freeFallY        : { y0 : real, v0 : real, g : real } -> real -> real

(* 2D rigid-body world *)
type body  = { pos : V.t, vel : V.t, mass : real }
type world = { bodies : body list, gravity : V.t,
               floor : real option, restitution : real, dt : real }
val step   : world -> world
val stepN' : int -> world -> world
val worldKinetic  : world -> real
val worldMomentum : world -> V.t
```

### Conventions

- An acceleration **field** `a : V.t -> V.t` maps a position to an acceleration.
  Constant gravity is `fn _ => V.v (0.0, ~g)`; a linear spring about the origin
  with stiffness `k` and mass `m` is `fn x => V.scale (~k/m, x)`.
- `semiImplicitEuler` (`v' = v + a(x)·dt; x' = x + v'·dt`) and `leapfrog`
  (velocity Verlet) are **symplectic**: the energy of a harmonic oscillator
  stays bounded over arbitrarily many steps. `explicitEuler`
  (`x' = x + v·dt; v' = v + a(x)·dt`) is **not** — its energy grows without
  bound. The test-suite pins both the symplectic bound and the explicit drift.
- For a **constant** acceleration (free fall, projectile) velocity Verlet is
  *exact*: a step reproduces the quadratic `x(t)` and linear `v(t)` to rounding.
- The closed forms use the launch-from-origin convention: a projectile fired
  with speed `v0` at `angle` radians has range `v0²·sin(2·angle)/g`, apex
  `v0²·sin²(angle)/(2g)`, time of flight `2·v0·sin(angle)/g`; `freeFallY` is
  `y0 + v0·t − ½·g·t²`.
- `world.step` integrates every body with semi-implicit Euler under the
  constant `gravity`. When `floor = SOME yf`, a body crossing below `yf` is
  clamped to `yf` and its vertical velocity reflected and scaled by
  `restitution` (0 = inelastic, 1 = elastic). `step` is pure (`world -> world`).
- Everything is pure: no FFI, randomness, or wall-clock, so the same inputs
  produce the same reals on every run, machine, and compiler.

## Build & test

```
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make example     # build + run examples/demo.sml (writes assets/trajectory.txt)
make clean
```

Both compilers run the same strict-TDD suite, seeded with closed-form vectors:
the 45° projectile range `v0²/g`, apex and time-of-flight identities,
free-fall `y(t)`, the exactness of velocity Verlet under constant gravity, the
oscillator energy bound for the symplectic methods versus the explicit-Euler
drift, and the rigid-body world's free-fall closed form, momentum/energy
helpers, and floor constraint.

## Example

`make example` renders a 45° projectile arc as an ASCII grid, prints a
`(t, x, y)` sample table, and integrates a bouncing ball in the rigid-body
world (output is byte-identical under MLton and Poly/ML, and committed to
[`assets/trajectory.txt`](assets/trajectory.txt)):

```
=== sml-physics demo =========================================

Projectile: v0 = 20.0 m/s, angle = 45 deg, g = 9.8 m/s^2
  range          = 40.8163 m   (45 deg: v0^2/g)
  apex height    = 10.2041 m
  time of flight = 2.8862 s

Trajectory (x ->, y ^):
  .........................***********.........................
  .....................****...........****.....................
  ..................***...................***..................
  ................**.........................**................
  ..............**.............................**..............
  ............**.................................**............
  ...........*.....................................*...........
  .........**.......................................**.........
  ........*...........................................*........
  .......*.............................................*.......
  .....**...............................................**.....
  ....*...................................................*....
  ...*.....................................................*...
  ..*.......................................................*..
  .*.........................................................*.
  *...........................................................*
  -------------------------------------------------------------

Samples (analytic):
      t        x        y
    0.000    0.000    0.000
    0.361    5.102    4.464
    0.722   10.204    7.653
    1.082   15.306    9.566
    1.443   20.408   10.204
    1.804   25.510    9.566
    2.165   30.612    7.653
    2.525   35.714    4.464
    2.886   40.816   -0.000

Bouncing ball (restitution 0.6, dt 0.01, drop from 10 m):
    step       t        y       vy
       0   0.000   10.000    0.000
     150   1.500    0.561    7.722
     300   3.000    1.046   -6.978
     450   4.500    0.434   -0.340
     600   6.000    0.000    0.037
     750   7.500    0.000    0.037
     900   9.000    0.000    0.037
    1050  10.500    0.000    0.037
    1200  12.000    0.000    0.037

=============================================================
```

(The ball's tiny steady `vy = 0.037` once it settles is the fixed-step
clamp/restitution equilibrium — a deterministic discrete-integration artifact,
identical on both compilers.)

### Poly/ML note

CI builds Poly/ML 5.9.1 from source rather than using the Ubuntu package
(Poly/ML 5.7.1), whose X86 code generator crashes (`asGenReg raised while
compiling`) on heavy real-arithmetic code. See `.github/workflows/ci.yml`.

## License

MIT — see [LICENSE](LICENSE).
