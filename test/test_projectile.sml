(* test_projectile.sml -- closed-form projectile and free-fall reference vectors.

   The launch-from-origin projectile (range, apex, time of flight) and the
   free-fall height are pinned to their textbook closed forms.  The headline
   reference: a 45-degree launch has range v0^2 / g. *)

structure ProjectileTests =
struct
  open Support
  structure P = Physics

  fun run () =
    let
      val g = 9.8

      val () = Harness.section "projectile: 45-degree range is v0^2/g"

      val v0 = 20.0
      val ang45 = Math.pi / 4.0
      val r45 = P.projectileRange { v0 = v0, angle = ang45, g = g }
      val () = checkApproxTol 1E~9 "range at 45 deg = v0^2/g"
                 (v0 * v0 / g, r45)

      val () = Harness.section "projectile: apex, time of flight, landing"

      val apex = P.projectileApex { v0 = v0, angle = ang45, g = g }
      (* apex = v0^2 sin^2/(2g); at 45 deg sin^2 = 1/2 *)
      val () = checkApproxTol 1E~9 "apex at 45 deg = v0^2/(4g)"
                 (v0 * v0 / (4.0 * g), apex)

      val tof = P.projectileTime { v0 = v0, angle = ang45, g = g }
      val () = checkApproxTol 1E~9 "time of flight = 2 v0 sin/g"
                 (2.0 * v0 * Math.sin ang45 / g, tof)

      (* at the time of flight the projectile is back at launch height (y=0)
         and has travelled exactly the range horizontally *)
      val land = P.projectilePos { v0 = v0, angle = ang45, g = g } tof
      val () = checkApproxTol 1E~9 "lands at y = 0" (0.0, V.y land)
      val () = checkApproxTol 1E~9 "lands at x = range" (r45, V.x land)

      (* the apex height equals the analytic peak at t = tof/2 *)
      val mid = P.projectilePos { v0 = v0, angle = ang45, g = g } (tof / 2.0)
      val () = checkApproxTol 1E~9 "y at tof/2 equals apex" (apex, V.y mid)

      val () = Harness.section "projectile: complementary angles share range"

      val r30 = P.projectileRange { v0 = v0, angle = Math.pi / 6.0, g = g }
      val r60 = P.projectileRange { v0 = v0, angle = Math.pi / 3.0, g = g }
      val () = checkApproxTol 1E~9 "range(30) = range(60)" (r30, r60)
      val () = Harness.check "45 deg maximizes range" (r45 > r30)

      val () = Harness.section "free fall: y(t) = y0 + v0 t - 1/2 g t^2"

      val () = checkApproxTol 1E~12 "drop from rest: y(2) = -2g"
                 (~(2.0 * g), P.freeFallY { y0 = 0.0, v0 = 0.0, g = g } 2.0)
      val () = checkApproxTol 1E~12 "from 100 m: y(2) = 100 - 2g"
                 (100.0 - 2.0 * g, P.freeFallY { y0 = 100.0, v0 = 0.0, g = g } 2.0)
      val () = checkApproxTol 1E~12 "thrown up: y(0) = y0"
                 (5.0, P.freeFallY { y0 = 5.0, v0 = 3.0, g = g } 0.0)
    in
      ()
    end
end
