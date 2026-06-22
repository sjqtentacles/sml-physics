(* demo.sml

   A deterministic tour of `sml-physics`: it renders a projectile arc as an
   ASCII grid of '*' on '.', prints a (t, x, y) sample table, and integrates a
   bouncing ball in the rigid-body `world` showing the height decaying with a
   restitution of 0.6.  Every number comes from a closed form or a fixed-step
   integrator, so the output is byte-identical under MLton and Poly/ML.

   The full report is written to assets/trajectory.txt and echoed to stdout.

   Build and run with `make example`. *)

structure P = Physics
structure V = Physics.V

(* Real formatting that is byte-identical across compilers (fixed decimals;
   always includes a decimal point), with a leading "-" rather than SML's "~". *)
fun fmt k x = Real.fmt (StringCvt.FIX (SOME k)) x
fun fmtD k x =
  let val s = fmt k x
  in if String.isPrefix "~" s then "-" ^ String.extract (s, 1, NONE) else s end

val buf : string list ref = ref []
fun line s = buf := (s ^ "\n") :: !buf
fun emit s = buf := s :: !buf

(* ---- projectile parameters ---- *)
val v0 = 20.0
val angle = Math.pi / 4.0          (* 45 degrees *)
val g = 9.8
val par = { v0 = v0, angle = angle, g = g }

val range = P.projectileRange par
val apex  = P.projectileApex par
val tof   = P.projectileTime par

val () = line "=== sml-physics demo ========================================="
val () = line ""
val () = line ("Projectile: v0 = " ^ fmt 1 v0 ^ " m/s, angle = 45 deg, g = "
               ^ fmt 1 g ^ " m/s^2")
val () = line ("  range          = " ^ fmt 4 range ^ " m   (45 deg: v0^2/g)")
val () = line ("  apex height    = " ^ fmt 4 apex ^ " m")
val () = line ("  time of flight = " ^ fmt 4 tof ^ " s")
val () = line ""

(* ---- ASCII arc: one column per x sample, '*' at the trajectory height ---- *)
val W = 61
val H = 16
val grid = Array.array (W * H, #".")
fun put (col, row) =
  if col >= 0 andalso col < W andalso row >= 0 andalso row < H
  then Array.update (grid, row * W + col, #"*") else ()

val cosA = Math.cos angle
val () =
  let
    fun go i =
      if i >= W then ()
      else
        let
          val x = range * real i / real (W - 1)
          val t = x / (v0 * cosA)
          val y = V.y (P.projectilePos par t)
          val row = Real.round ((1.0 - y / apex) * real (H - 1))
        in put (i, row); go (i + 1) end
  in go 0 end

val () = line "Trajectory (x ->, y ^):"
val () =
  let
    fun rows r =
      if r >= H then ()
      else
        let
          val cs = CharVector.tabulate (W, fn c => Array.sub (grid, r * W + c))
        in line ("  " ^ cs); rows (r + 1) end
  in rows 0 end
val () = line ("  " ^ CharVector.tabulate (W, fn _ => #"-"))
val () = line ""

(* ---- (t, x, y) sample table ---- *)
val () = line "Samples (analytic):"
val () = line "      t        x        y"
val () =
  let
    val nS = 8
    fun rowAt k =
      let
        val t = tof * real k / real nS
        val pos = P.projectilePos par t
      in
        line ("   " ^ StringCvt.padLeft #" " 6 (fmtD 3 t)
              ^ "  " ^ StringCvt.padLeft #" " 7 (fmtD 3 (V.x pos))
              ^ "  " ^ StringCvt.padLeft #" " 7 (fmtD 3 (V.y pos)))
      end
    fun go k = if k > nS then () else (rowAt k; go (k + 1))
  in go 0 end
val () = line ""

(* ---- bouncing ball in the rigid-body world ---- *)
val dt = 0.01
val world0 =
  { bodies = [ { pos = V.v (0.0, 10.0), vel = V.v (0.0, 0.0), mass = 1.0 } ]
  , gravity = V.v (0.0, ~g)
  , floor = SOME 0.0, restitution = 0.6, dt = dt }

val () = line "Bouncing ball (restitution 0.6, dt 0.01, drop from 10 m):"
val () = line "    step       t        y       vy"
val () =
  let
    fun bodyOf w = hd (#bodies w)
    fun report (stepNo, w) =
      let
        val b = bodyOf w
        val t = real stepNo * dt
      in
        line ("   " ^ StringCvt.padLeft #" " 5 (Int.toString stepNo)
              ^ "  " ^ StringCvt.padLeft #" " 6 (fmtD 3 t)
              ^ "  " ^ StringCvt.padLeft #" " 7 (fmtD 3 (V.y (#pos b)))
              ^ "  " ^ StringCvt.padLeft #" " 7 (fmtD 3 (V.y (#vel b))))
      end
    fun go (stepNo, w, k) =
      if k > 8 then ()
      else (report (stepNo, w); go (stepNo + 150, P.stepN' 150 w, k + 1))
  in go (0, world0, 0) end
val () = line ""
val () = line "============================================================="

(* ---- flush to assets/ and stdout ---- *)
val report = String.concat (List.rev (!buf))
val () =
  let val os = TextIO.openOut "assets/trajectory.txt"
  in TextIO.output (os, report); TextIO.closeOut os end
val () = print report
