(* test_integrators.sml -- symplectic integrators against analytic solutions.

   Two contracts are pinned here:

   1. For a CONSTANT acceleration (free fall / projectile) velocity Verlet
      (leapfrog) is exact -- a step reproduces the quadratic x(t) and linear
      v(t) closed forms to rounding -- so it matches the analytic trajectory to
      a tight tolerance.

   2. For a harmonic oscillator a(x) = -x the symplectic methods (leapfrog,
      semi-implicit Euler) conserve energy to a bounded O(dt^k) error over
      thousands of steps, whereas explicit (forward) Euler pumps energy in and
      drifts away.  We check the symplectic bound AND the explicit drift. *)

structure IntegratorTests =
struct
  open Support
  structure P = Physics

  (* harmonic oscillator a(x) = -x  (k = m = 1, omega = 1) *)
  fun spring x = V.scale (~1.0, x)
  fun oscEnergy ({ pos, vel } : P.pstate) =
    0.5 * V.lengthSq vel + 0.5 * V.lengthSq pos

  (* constant downward gravity *)
  val g = 9.8
  fun grav (_ : V.t) = V.v (0.0, ~g)

  fun run () =
    let
      val () = Harness.section "integrators: structural contract"

      val s0 = { pos = V.v (1.0, 0.0), vel = V.v (0.0, 0.0) }
      val traj = P.trajectory (P.leapfrog spring 0.01) 10 s0
      val () = Harness.checkInt "trajectory of 10 steps has 11 states"
                 (11, List.length traj)
      val sN = P.stepN (P.leapfrog spring 0.01) 10 s0
      val () = checkVecTol eps "stepN agrees with last of trajectory"
                 (#pos (List.last traj), #pos sN)

      val one = P.trajectory (P.leapfrog spring 0.01) 0 s0
      val () = Harness.checkInt "trajectory of 0 steps is the initial state"
                 (1, List.length one)
      (* a stepper that gives up, so that a runaway loop fails the test *)
      exception Ran
      fun refuse (_ : P.pstate) : P.pstate = raise Ran
      val neg = P.trajectory refuse ~1 s0 handle Ran => []
      val () = Harness.checkInt "trajectory of -1 steps has 1 state" (1, List.length neg)
      val () = Harness.check "trajectory of -1 steps is the initial state"
                 (case neg of [s] => vApproxTol 0.0 (#pos s0, #pos s) | _ => false)

      val () = Harness.section "position Verlet velocity"
      val () = checkVecTol eps "uniform motion at 2 units/s"
                 (V.v (2.0, 0.0),
                  P.verletVel 0.5 { prev = V.v (0.0, 0.0), cur = V.v (1.0, 0.0) })
      (* y(t) = -4.9 t^2 sampled at t = 1 and 1.1: v(1.05) = -9.8 * 1.05 *)
      val () = checkVecTol 1E~9 "free fall: velocity at the midpoint"
                 (V.v (0.0, ~9.8 * 1.05),
                  P.verletVel 0.1 { prev = V.v (0.0, ~4.9), cur = V.v (0.0, ~4.9 * 1.21) })

      val () = Harness.section "leapfrog is exact for constant gravity"

      (* free fall from rest at y0 = 100 *)
      val y0 = 100.0
      val sFall0 = { pos = V.v (0.0, y0), vel = V.v (0.0, 0.0) }
      val dt = 0.01
      val n = 500
      val sFall = P.stepN (P.leapfrog grav dt) n sFall0
      val t = real n * dt
      val yExact = P.freeFallY { y0 = y0, v0 = 0.0, g = g } t
      val () = checkApproxTol 1E~6 "leapfrog free-fall y matches y0 - 1/2 g t^2"
                 (yExact, V.y (#pos sFall))
      val () = checkApproxTol 1E~6 "leapfrog free-fall vy matches -g t"
                 (~(g * t), V.y (#vel sFall))

      (* projectile: leapfrog reproduces the analytic parabola exactly *)
      val v0 = 30.0
      val ang = Math.pi / 4.0
      val sProj0 = { pos = V.v (0.0, 0.0)
                   , vel = V.v (v0 * Math.cos ang, v0 * Math.sin ang) }
      val nP = 200
      val sProj = P.stepN (P.leapfrog grav dt) nP sProj0
      val tP = real nP * dt
      val pExact = P.projectilePos { v0 = v0, angle = ang, g = g } tP
      val () = checkVecTol 1E~6 "leapfrog projectile matches analytic parabola"
                 (pExact, #pos sProj)

      val () = Harness.section "symplectic energy conservation vs Euler drift"

      val osc0 = { pos = V.v (1.0, 0.0), vel = V.v (0.0, 0.0) }
      val e0 = oscEnergy osc0      (* = 0.5 *)
      val nSteps = 5000
      val hdt = 0.01

      val leap = P.stepN (P.leapfrog spring hdt) nSteps osc0
      val eLeap = oscEnergy leap
      val () = checkApproxTol 1E~3 "leapfrog conserves oscillator energy"
                 (e0, eLeap)

      val semi = P.stepN (P.semiImplicitEuler spring hdt) nSteps osc0
      val eSemi = oscEnergy semi
      val () = checkApproxTol 2E~2 "semi-implicit Euler keeps energy bounded"
                 (e0, eSemi)

      val expl = P.stepN (P.explicitEuler spring hdt) nSteps osc0
      val eExpl = oscEnergy expl
      (* explicit Euler pumps energy: after 5000 steps it has grown well past e0 *)
      val () = Harness.check "explicit Euler energy drifts upward (> 1.3 e0)"
                 (eExpl > 1.3 * e0)
      val () = Harness.check "symplectic energy error << explicit Euler error"
                 (Real.abs (eLeap - e0) < Real.abs (eExpl - e0))
    in
      ()
    end
end
