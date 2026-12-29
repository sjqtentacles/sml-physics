(* test_world.sml -- the 2D rigid-body world.

   `step` integrates every body with semi-implicit Euler under constant gravity.
   For a single body from rest this has the exact closed form
       v_n = n a dt,   x_n = x0 + a dt^2 * n(n+1)/2,
   which we pin.  Momentum / kinetic helpers are checked against hand values,
   and the optional floor constraint is checked for containment (no body falls
   through) and for an elastic bounce reversing the vertical velocity. *)

structure WorldTests =
struct
  open Support
  structure P = Physics

  val g = 9.8

  fun run () =
    let
      val () = Harness.section "world: single-body free fall closed form"

      val dt = 0.01
      val w0 =
        { bodies = [ { pos = V.v (0.0, 0.0), vel = V.v (0.0, 0.0), mass = 1.0 } ]
        , gravity = V.v (0.0, ~g)
        , floor = NONE, restitution = 0.0, dt = dt }
      val n = 100
      val wN = P.stepN' n w0
      val b = hd (#bodies wN)
      (* semi-implicit Euler: x_n = a dt^2 * n(n+1)/2 *)
      val xExpect = ~g * dt * dt * (real n * (real n + 1.0) / 2.0)
      val () = checkApproxTol 1E~9 "free-fall y after 100 steps"
                 (xExpect, V.y (#pos b))
      val () = checkApproxTol 1E~12 "free-fall vy = -g n dt"
                 (~(g * real n * dt), V.y (#vel b))

      val () = Harness.check "stepN' agrees with repeated step"
                 (let val w1 = P.step (P.step (P.step w0))
                      val w2 = P.stepN' 3 w0
                      val p1 = #pos (hd (#bodies w1))
                      val p2 = #pos (hd (#bodies w2))
                  in vApproxTol eps (p1, p2) end)

      val () = Harness.section "world: momentum and kinetic energy"

      val wMom =
        { bodies = [ { pos = V.zero, vel = V.v (1.0, 0.0), mass = 2.0 }
                   , { pos = V.zero, vel = V.v (~1.0, 0.0), mass = 2.0 } ]
        , gravity = V.zero, floor = NONE, restitution = 0.0, dt = dt }
      val () = checkVecTol eps "opposing momenta cancel"
                 (V.zero, P.worldMomentum wMom)
      val () = checkApproxTol eps "kinetic = 0.5*2*1 + 0.5*2*1 = 2"
                 (2.0, P.worldKinetic wMom)
      (* with zero gravity momentum is conserved across a step *)
      val () = checkVecTol eps "momentum conserved (no gravity)"
                 (P.worldMomentum wMom, P.worldMomentum (P.step wMom))

      val () = Harness.section "world: floor constraint"

      (* inelastic floor: body settles exactly on the plane *)
      val wInel =
        { bodies = [ { pos = V.v (0.0, 1.0), vel = V.v (0.0, 0.0), mass = 1.0 } ]
        , gravity = V.v (0.0, ~g)
        , floor = SOME 0.0, restitution = 0.0, dt = dt }
      val wInelN = P.stepN' 1000 wInel
      val bi = hd (#bodies wInelN)
      val () = checkApproxTol 1E~9 "inelastic body rests on floor y=0"
                 (0.0, V.y (#pos bi))

      (* elastic floor: containment + the bounce reverses vy at least once *)
      val wEla =
        { bodies = [ { pos = V.v (0.0, 1.0), vel = V.v (0.0, 0.0), mass = 1.0 } ]
        , gravity = V.v (0.0, ~g)
        , floor = SOME 0.0, restitution = 1.0, dt = dt }
      fun scan (0, w, minY, sawUp) = (minY, sawUp)
        | scan (k, w, minY, sawUp) =
            let
              val w' = P.step w
              val bb = hd (#bodies w')
              val yy = V.y (#pos bb)
              val vy = V.y (#vel bb)
            in scan (k - 1, w', Real.min (minY, yy), sawUp orelse vy > 0.0) end
      val (minY, sawUp) = scan (3000, wEla, 1.0, false)
      val () = Harness.check "elastic body never falls through floor"
                 (minY >= ~1E~9)
      val () = Harness.check "elastic body bounces upward (vy>0 seen)" sawUp

      val () = Harness.section "world: bounce inside the step"

      fun world (y, vy, gy, e, dt) =
        { bodies = [ { pos = V.v (0.0, y), vel = V.v (3.0, vy), mass = 1.0 } ]
        , gravity = V.v (0.0, gy), floor = SOME 0.0, restitution = e, dt = dt }
      fun state w =
        let val b = hd (#bodies w) in V.v (V.y (#pos b), V.y (#vel b)) end
      fun after w = state (P.step w)

      (* highest y in each group of 100 steps, once the ball has bounced: the
         ball falls for 45 steps, so each group holds a full flight *)
      fun peak (0, w, hi) = (hi, w)
        | peak (k, w, hi) =
            let val w' = P.step w
            in peak (k - 1, w', Real.max (hi, V.x (state w'))) end
      fun peaks (0, _) = []
        | peaks (k, w) = let val (hi, w') = peak (100, w, ~1.0) in hi :: peaks (k - 1, w') end
      val his = peaks (30, P.stepN' 50 wEla)
      val () = Harness.check "elastic bounce keeps its height (30 groups)"
                 (List.all (fn hi => Real.abs (hi - 1.0) <= 5E~4) his)

      (* no gravity: hit the floor half way through, leave at half speed *)
      val () = checkVecTol eps "no gravity, restitution 0.5"
                 (V.v (0.025, 0.5), after (world (0.05, ~1.0, 0.0, 0.5, 0.1)))
      (* g = -10, dt = 0.1, u = vy - 0.5 = -1, h = 0.022: impact speed 1.2 after
         0.02, then 0.08 of flight at 1.2 (or 0.6) upward *)
      val () = checkVecTol eps "g = -10, restitution 1"
                 (V.v (0.064, 0.9), after (world (0.022, ~0.5, ~10.0, 1.0, 0.1)))
      val () = checkVecTol eps "g = -10, restitution 0.5"
                 (V.v (0.016, 0.3), after (world (0.022, ~0.5, ~10.0, 0.5, 0.1)))
      val () = checkVecTol eps "horizontal motion is not affected"
                 (V.v (0.3, 3.0),
                  let val b = hd (#bodies (P.step (world (0.022, ~0.5, ~10.0, 0.5, 0.1))))
                  in V.v (V.x (#pos b), V.x (#vel b)) end)

      fun settled e = state (P.stepN' 2000 (world (1.0, 0.0, ~g, e, 0.01)))
      val () = checkVecTol 0.0 "restitution 0.6 comes to rest" (V.zero, settled 0.6)
      val () = checkVecTol 0.0 "restitution 0 comes to rest" (V.zero, settled 0.0)
      val () = checkVecTol 0.0 "a body resting on the floor stays (restitution 1)"
                 (V.zero, state (P.stepN' 10 (world (0.0, 0.0, ~g, 1.0, 0.01))))
      val () = checkVecTol eps "starting below the floor, moving up: not turned back"
                 (V.v (0.0, 0.902), after (world (~1.0, 1.0, ~g, 1.0, 0.01)))
    in
      ()
    end
end
