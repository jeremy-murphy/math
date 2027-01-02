<!-- Copyright Jeremy W. Murphy 2027.
     Distributed under the Boost Software License, Version 1.0.
     https://www.boost.org/LICENSE_1_0.txt -->
# When the floating-point hyper-Catalan number is exact

`hyper_catalan` in `boost/math/special_functions/hyper_catalan.hpp` keeps the result of `powered_hyper_catalan(1, ...)`
where a test shows that it is C_m exactly, and otherwise takes its integer path. This is the proof of that test, in Coq
8.18 (Rocq's earlier name) with Flocq 4.1.3.

## The model

- The arithmetic is Flocq's FLX format of precision `prec` > 1, rounded to nearest with any rule `choice` for ties,
  and no underflow or overflow. That is sound here, because every value lies between 1/170 and L!, and L! is finite
  in the type.
- `bc` is `binomial_coefficient<T>`, `multinomial_fp` is the `std::accumulate` of `hyper_catalan_multinomial`, and
  `hc_fp` is `powered_hyper_catalan(1, ...)` before its final rounding. `to_integer` is that rounding,
  `ceil(x - 0.5)`.
- A type m = [m2, m3, ...] is a list of counts, with E - 1 = `edges m`, F = `faces m`, and D = `shapes m`, the
  number of nonzero counts.

## The results

With u = 2^-prec, gamma_N = N u / (1 - N u) and N = 11 D + 2:

- `bc_err`: a binomial coefficient from the table is within gamma_10 of the exact one.
- `hc_err` (Theorem 1): if E <= L, then |x - C_m| <= gamma_N C_m for x = `hc_fp m`.
- `hc_exact_closed`: the exact value of the same expression is C_m = (E - 1)! / ((E - F)! m2! m3! ...).
- `hc_exact_when_small` (Theorem 2): if also N <= 2^c, 4 N u <= 1 and x < 2^(prec - 2 - c), then `to_integer x` is C_m.
- `hc_exact_when_result_small`: the same holds when the test is on the rounded result, as the code makes it.
- `hc_exact_when_result_small_fused`: the same holds, if 8 N u <= 1, when the compiler fuses the last multiplication
  into the subtraction of 1/2, as by an FMA.

## The hypotheses

- `t_err`: each entry j <= L of the factorial table is within u j! of j!. This is checked exhaustively in exact
  integers, not in Coq. It holds for `float`, `double`, x87 `long double`, `cpp_bin_float_50` and
  `cpp_bin_float_100`, with a largest relative error of 0.98 u.
- `L_small`: L < 2^prec, and `u_small`: 20 u <= 1.
- C_m is an integer, because it counts subdivisions. Theorem 2 takes it as the hypothesis `hc_exact m = IZR z`.

## Building

```
coqc -Q . HCB Gamma.v && coqc -Q . HCB HCBound.v && coqc -Q . HCB Audit.v
```

or `coq_makefile -f _CoqProject -o Makefile && make`. `Audit.v` prints the theorems and the axioms that they depend on:
only those of Coq's classical real numbers and Flocq (`ClassicalDedekindReals.sig_forall_dec`, `sig_not_dec`,
`functional_extensionality_dep` and `classic`). No proof is admitted.

`Gamma.v` holds the constants gamma_k of N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed.,
section 3.1, and his Lemma 3.3.
