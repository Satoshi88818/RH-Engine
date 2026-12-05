import json, math, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
D = json.load(open('nf_arch.json')); rows = json.load(open('nf_law.json')); sig = json.load(open('nf_signature.json'))
Ls = np.array(sorted(float(k) for k in D)); keys = [f"{L:.3f}" for L in Ls]; lm = lambda M: float(np.linalg.eigvalsh(np.array(M))[0])
g = {a: np.array([lm(D[k]['B%d' % a]) for k in keys]) for a in (0, 1)}; h = {a: np.array([lm(np.array(D[k]['Mz']) + np.array(D[k]['B%d' % a])) for k in keys]) for a in (0, 1)}
f, ax = plt.subplots(1, 3, figsize=(16, 4.8))
ax[0].plot(Ls, g[0], label='g₀(L): even L-function, conductor 1'); ax[0].plot(Ls, g[1], label='g₁(L): odd L-function, conductor 1'); ax[0].plot(Ls, h[0], '--', label='h₀(L): ζ_K, K real'); ax[0].plot(Ls, h[1], '--', label='h₁(L): ζ_K, K imaginary')
for q in (3, 5, 8, 13, 21): ax[0].axhline(-math.log(q), color='gray', lw=.5, ls=':'); ax[0].text(1.52, -math.log(q), f'−ln {q}', fontsize=7, va='center')
ax[0].set(xlabel='L = ln λ', ylabel='smallest eigenvalue (conductor 1)', title='Universal curves: the form is positive when λ_min + ln q > 0', xlim=(0.3, 1.6)); ax[0].legend(fontsize=7)
for a, c, lab in ((0, 'C0', 'even'), (1, 'C1', 'odd')):
    rr = [r for r in rows if r['a'] == a and r['Lc_L'] is not None and np.isfinite(r['Lc_L'])]; ax[1].plot([math.log(r['q']) for r in rr], [r['Lc_L'] for r in rr], 'o-', color=c, label=f'L(s, χ), {lab}')
    rr = [r for r in rows if r['a'] == a and r['Lc_K'] is not None and np.isfinite(r['Lc_K'])]; ax[1].plot([math.log(r['q']) for r in rr], [r['Lc_K'] for r in rr], 's--', color=c, label=f'ζ_K, K {"real" if a == 0 else "imaginary"}')
ax[1].set(xlabel='ln |D|', ylabel='L_c: onset of indefiniteness (archimedean term only)', title='The onset moves out with the discriminant'); ax[1].legend(fontsize=7)
for a, c in ((0, 'C0'), (1, 'C1')):
    rr = [r for r in rows if r['a'] == a and r['Lc_L'] is not None and np.isfinite(r['Lc_L'])]
    ax[2].plot([math.log(r['q']) for r in rr], [r['Lc_L'] - 0.5 * math.log(r['n_L']) for r in rr], 'o-', color=c, label=f'L(s, χ), {"even" if a == 0 else "odd"}')
ax[2].set(xlabel='ln |D|', ylabel='L_c − ½ ln(first prime power that enters)', title='Offset from the first prime: grows with the discriminant'); ax[2].legend(fontsize=7)
plt.tight_layout(); plt.savefig('rh_numberfield_arch.png', dpi=125)
# ---- law check against the direct bisection and README tables
sg = {a: CubicSpline(Ls, g[a]) for a in (0, 1)}; sh = {a: CubicSpline(Ls, h[a]) for a in (0, 1)}
Lc = lambda spl, lq: brentq(lambda L: spl(L) + lq, Ls[0], Ls[-1])
chk = [(n, Lc(sg[a], math.log(q)), d) for n, q, a, d in (("χ₋₃ (q = 3)", 3, 1, 0.4140), ("χ₅ (q = 5)", 5, 0, 0.4560), ("χ₋₄ (q = 4)", 4, 1, 0.6046), ("χ₈ (q = 8)", 8, 0, 0.6667))]
fm = lambda x: "none up to L = 1.5" if (x is None or not np.isfinite(x)) else f"{x:.3f}"
t1 = "\n".join(f"| {n} | {law:.4f} | {d:.4f} |" for n, law, d in chk)
tab = []
for r in rows:
    tL = 0.5 * math.log(r['n_L']); tK = 0.5 * math.log(r['n_K'])
    tab.append(f"| {r['D']} | {'even' if r['a'] == 0 else 'odd'} | {r['n_L']} | {fm(r['Lc_L'])} | {r['n_K']} | {fm(r['Lc_K'])} |")
t2 = "\n".join(tab)
t3 = "\n".join(f"| {s['L']} | {s['field']} | {s['min_full']:+.2e} | {s['min_arch']:+.3f} | {s['neg_nopole_full']} | {s['neg_nopole_arch']} |" for s in sig)
md = f"""# Extending the Weil-form experiments to number fields: stages 1 and 2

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
{t1}

**Convergence.** λ_min(B_a(L)) is converged in the number of basis functions: for odd parity −1.9061 at N = 16, 24 and 32 (L = 1.5), −2.0102 at N = 16 and 32 (L = 2), −2.1107 (L = 3); for even parity −3.1740/−3.1741 (L = 1.5) and −4.1096 (L = 3).

**Onsets for fundamental discriminants D** (L(s, χ_D) alone, and ζ_K = ζ · L(s, χ_D)); "first n" is the smallest prime power with a nonzero weight, χ_D(n) ≠ 0 for L(s, χ) and 1 + χ_D(n) ≠ 0 for ζ_K (for K with 2 inert it is 4, not 2):

| D | parity | first n (L) | L_c, L(s, χ) | first n (ζ_K) | L_c, ζ_K |
|---|---|---|---|---|---|
{t2}

(The second column of L_c entries is computed from the curve h_a; values of "none up to L = 1.5" mean the archimedean form stays positive on the whole computed range.)

**Signature of the form without its pole terms** (N = 16; full form = ζ part + L(s, χ) part):

| L | field | smallest eigenvalue, full | smallest eigenvalue, archimedean only | negative directions, full | negative directions, archimedean only |
|---|---|---|---|---|---|
{t3}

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
"""
open('/mnt/user-data/outputs/README_numberfield_stage12.md', 'w').write(md); print("ok", len(md))
