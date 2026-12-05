# Extending the Weil-form experiments to number fields: stages 1 and 2

## Summary

I extended the Weil-form computation of `README_weil_archimedean.md` to quadratic number fields K, using ζ_K = ζ · L(s, χ_D). The explicit formula for ζ_K is then the sum of the two I had already validated, so the forms simply add: the Γ-factors Γ_R(s)² (K real) or Γ_R(s)Γ_R(s+1) = Γ_C(s) (K imaginary) come from the two factors, ln|D| is the conductor term, and a prime ideal of norm p (split) or p² (inert) enters through the weight Λ(n)(1 + χ_D(n)).

1. **An exact law for the archimedean-only form.** The conductor q enters that form only through (ln q)·I, so its smallest eigenvalue is g_a(L) + ln q for an L-function and h_a(L) + ln q for ζ_K, where g_a and h_a are universal curves depending only on the parity a. The onset L_c where the archimedean term alone first fails to be positive is therefore the root of g_a(L) = −ln q (or h_a(L) = −ln q). This reproduces the four onsets I had found by bisection to 10⁻⁴ (table below), and gives L_c for any conductor from one curve.
2. **The onset moves out with the discriminant.** For small conductors the archimedean-only form fails shortly after the first prime enters. For larger |D| it stays positive far beyond it: for even characters L_c grows roughly in proportion to ln q at large L (about 1.6 per unit of ln q), and for odd characters with q ≥ 9 the form is positive at every support I computed (L up to 3), because g₁ decreases only very slowly (−1.906, −2.010, −2.111 at L = 1.5, 2, 3).
3. **The signature structure persists.** For Q(i), Q(√−3), Q(√5), Q(√2), at L = 0.7 and 1.0, the full form has exactly one negative direction once the pole terms are removed (8 of 8 cases); the archimedean-only form has one or two.

This is a finite-support statement. It says that the archimedean place (with its ln|D|) alone keeps the Weil form positive on [1/λ, λ] for λ up to a bound growing with the discriminant, and that primes are needed beyond. It does not say anything about all supports, which is the real problem.

## 1. Setting

For K = Q(√D) the zeros of ζ_K are those of ζ together with those of L(s, χ_D) (checked for Q(i) with PARI: its first zeros 6.0209, 10.2438, 12.9881, 14.1347, … are the union). Both factors' forms are in the same basis (Legendre polynomials on [−L, L]), so M_K = M_ζ + M_χ and M_K,arch = M_ζ,arch + M_χ,arch. In M_χ,arch the only dependence on q is (ln q)·I; the parity enters through the Γ-factor. So with B_a(L) the conductor-1 form of parity a:

> λ_min(M_χ,arch) = λ_min(B_a(L)) + ln q, λ_min(M_K,arch) = λ_min(M_ζ,arch + B_a(L)) + ln q.

(The ζ part includes its pole terms, which is why h_a differs from g_a.)

## 2. Results

**The law against direct computation** (L_c for L(s, χ): root of g_a(L) = −ln q, against bisection of the full-matrix computation of `README_weil_archimedean.md`):

| character | law | direct |
|---|---|---|
| χ₋₃ (q = 3) | 0.4139 | 0.4140 |
| χ₅ (q = 5) | 0.4560 | 0.4560 |
| χ₋₄ (q = 4) | 0.6045 | 0.6046 |
| χ₈ (q = 8) | 0.6667 | 0.6667 |

**Convergence.** λ_min(B_a(L)) is converged in the number of basis functions: for odd parity −1.9061 at N = 16, 24 and 32 (L = 1.5), −2.0102 at N = 16 and 32 (L = 2), −2.1107 (L = 3); for even parity −3.1740/−3.1741 (L = 1.5) and −4.1096 (L = 3).

**Onsets for fundamental discriminants D** (L(s, χ_D) alone, and ζ_K = ζ · L(s, χ_D)); "first n" is the smallest prime power with a nonzero weight, χ_D(n) ≠ 0 for L(s, χ) and 1 + χ_D(n) ≠ 0 for ζ_K (for K with 2 inert it is 4, not 2):

| D | parity | first n (L) | L_c, L(s, χ) | first n (ζ_K) | L_c, ζ_K |
|---|---|---|---|---|---|
| 5 | even | 2 | 0.456 | 4 | 0.766 |
| 8 | even | 3 | 0.667 | 2 | 0.919 |
| 12 | even | 5 | 0.909 | 2 | 1.047 |
| 13 | even | 2 | 0.965 | 3 | 1.072 |
| 17 | even | 2 | 1.174 | 2 | 1.154 |
| 21 | even | 2 | 1.367 | 3 | 1.217 |
| 24 | even | 5 | none up to L = 1.5 | 2 | 1.255 |
| 28 | even | 3 | none up to L = 1.5 | 2 | 1.299 |
| 29 | even | 2 | none up to L = 1.5 | 4 | 1.309 |
| 33 | even | 2 | none up to L = 1.5 | 2 | 1.344 |
| 37 | even | 2 | none up to L = 1.5 | 3 | 1.374 |
| 40 | even | 3 | none up to L = 1.5 | 2 | 1.395 |
| 41 | even | 2 | none up to L = 1.5 | 2 | 1.401 |
| 44 | even | 3 | none up to L = 1.5 | 2 | 1.419 |
| 53 | even | 2 | none up to L = 1.5 | 4 | 1.466 |
| 56 | even | 3 | none up to L = 1.5 | 2 | 1.480 |
| 57 | even | 2 | none up to L = 1.5 | 2 | 1.484 |
| 60 | even | 7 | none up to L = 1.5 | 2 | 1.496 |
| -3 | odd | 2 | 0.414 | 3 | 0.625 |
| -4 | odd | 3 | 0.605 | 2 | 0.713 |
| -7 | odd | 2 | none up to L = 1.5 | 2 | 0.891 |
| -8 | odd | 3 | none up to L = 1.5 | 2 | 0.935 |
| -11 | odd | 2 | none up to L = 1.5 | 3 | 1.041 |
| -15 | odd | 2 | none up to L = 1.5 | 2 | 1.143 |
| -19 | odd | 2 | none up to L = 1.5 | 4 | 1.218 |
| -20 | odd | 3 | none up to L = 1.5 | 2 | 1.234 |
| -23 | odd | 2 | none up to L = 1.5 | 2 | 1.277 |
| -24 | odd | 5 | none up to L = 1.5 | 2 | 1.290 |
| -31 | odd | 2 | none up to L = 1.5 | 2 | 1.365 |
| -35 | odd | 2 | none up to L = 1.5 | 3 | 1.399 |
| -39 | odd | 2 | none up to L = 1.5 | 2 | 1.429 |
| -40 | odd | 3 | none up to L = 1.5 | 2 | 1.436 |
| -43 | odd | 2 | none up to L = 1.5 | 4 | 1.455 |
| -47 | odd | 2 | none up to L = 1.5 | 2 | 1.479 |
| -51 | odd | 2 | none up to L = 1.5 | 3 | 1.500 |
| -52 | odd | 3 | none up to L = 1.5 | 2 | none up to L = 1.5 |
| -55 | odd | 2 | none up to L = 1.5 | 2 | none up to L = 1.5 |
| -56 | odd | 3 | none up to L = 1.5 | 2 | none up to L = 1.5 |
| -59 | odd | 2 | none up to L = 1.5 | 3 | none up to L = 1.5 |

(The second column of L_c entries is computed from the curve h_a; values of "none up to L = 1.5" mean the archimedean form stays positive on the whole computed range.)

**Signature of the form without its pole terms** (N = 16; full form = ζ part + L(s, χ) part):

| L | field | smallest eigenvalue, full | smallest eigenvalue, archimedean only | negative directions, full | negative directions, archimedean only |
|---|---|---|---|---|---|
| 0.7 | Q(i) | +8.61e-03 | +0.042 | 1 | 1 |
| 0.7 | Q(sqrt-3) | +5.59e-04 | -0.245 | 1 | 2 |
| 0.7 | Q(sqrt5) | +6.14e-03 | +0.006 | 1 | 1 |
| 0.7 | Q(sqrt2) | +9.39e-02 | +0.476 | 1 | 1 |
| 1.0 | Q(i) | +5.88e-06 | -0.887 | 1 | 2 |
| 1.0 | Q(sqrt-3) | +1.42e-07 | -1.175 | 1 | 2 |
| 1.0 | Q(sqrt5) | +1.25e-05 | -0.725 | 1 | 2 |
| 1.0 | Q(sqrt2) | +1.09e-03 | -0.255 | 1 | 1 |

![Universal curves, onsets and offsets](rh_numberfield_arch.png)

## 3. Reading this

- The archimedean place carries a positivity margin proportional to ln|D|, the log of the discriminant (the root discriminant for fields of higher degree). That margin delays the point where primes become necessary, and quantifies how long.
- For the finite supports where primes are not yet needed, positivity of the Weil form is a statement about the Γ-factor alone. The "prime-by-prime" picture (each prime restores one direction) is the small-conductor regime.
- It does not change the infinite problem: beyond L_c the primes are needed, and their control for all supports is the open step.

## 4. Limitations

- Only quadratic fields; higher degree and Hecke characters are not done (I only checked with PARI that Dedekind zeta zeros can be computed).
- N = 16 for the tables; convergence in N was checked for the conductor-1 curves, up to L = 3, but not for the h_a curves, and L_c for ζ_K is capped at L = 1.5.
- The full forms were not computed for the whole discriminant table; the signature check covers four fields at two supports.
- Zero statistics and Li coefficients for number fields (stages 3 and 4) are not done.

## Files

`numberfield_arch.py` (builds the curves), `nf_arch.json` (the matrices B₀, B₁, M_ζ,arch for 38 values of L), `nf_law.py`, `nf_law.json` (the table), `nf_signature.json`, `build_nf.py`, `rh_numberfield_arch.png`. They use `weil_form.py`, `weil_char.py` and `cypari` (PARI) for the Kronecker symbol.
