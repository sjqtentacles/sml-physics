(* support.sml -- shared helpers for the sml-physics tests.

   Every quantity an integrator produces is floating point, so the suite
   compares against analytic solutions through an explicit epsilon (`approx`)
   rather than string or structural equality: `Real.toString` differs between
   MLton and Poly/ML, and a numerical method only matches the closed form up to
   its truncation/rounding error.  A tight `eps` (1e-12) pins exact algebraic
   identities; method-accuracy checks pass their own, looser tolerances inline. *)

structure Support =
struct
  structure V = Physics.V

  val eps = 1E~12

  fun approx (a, b) = Real.abs (a - b) <= eps
  fun approxTol tol (a, b) = Real.abs (a - b) <= tol

  fun checkApprox name (expected, actual) =
    Harness.check name (approx (expected, actual))

  fun checkApproxTol tol name (expected, actual) =
    Harness.check name (approxTol tol (expected, actual))

  (* Approximate equality of two 2D vectors within a tolerance. *)
  fun vApproxTol tol (a, b) =
    Real.abs (V.x a - V.x b) <= tol andalso Real.abs (V.y a - V.y b) <= tol

  fun checkVecTol tol name (expected, actual) =
    Harness.check name (vApproxTol tol (expected, actual))
end
