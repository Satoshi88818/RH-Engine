import json, math
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
try:
    from cypari import pari
except Exception:
    import subprocess; subprocess.run("pip install cypari --break-system-packages -q", shell=True); from cypari import pari
D = json.load(open('nf_arch.json')); Ls = np.array(sorted(float(k) for k in D)); keys = [f"{L:.3f}" for L in Ls]
lm = lambda M: float(np.linalg.eigvalsh(np.array(M))[0])
g = {a: np.array([lm(D[k]['B%d' % a]) for k in keys]) for a in (0, 1)}                                   # L-function alone
h = {a: np.array([lm(np.array(D[k]['Mz']) + np.array(D[k]['B%d' % a])) for k in keys]) for a in (0, 1)}  # zeta_K = zeta * L
sg = {a: CubicSpline(Ls, g[a]) for a in (0, 1)}; sh = {a: CubicSpline(Ls, h[a]) for a in (0, 1)}
def Lc(spl, lnq):
    f = lambda L: spl(L) + lnq
    return brentq(f, Ls[0], Ls[-1]) if f(Ls[0]) > 0 > f(Ls[-1]) else (None if f(Ls[0]) <= 0 else float('inf'))
print("check against the direct bisection values from the full-matrix computation (N = 16):")
for name, q, a, direct in [("chi_-3", 3, 1, 0.4140), ("chi_5", 5, 0, 0.4560), ("chi_-4", 4, 1, 0.6046), ("chi_8", 8, 0, 0.6667)]:
    print(f"  {name}: law gives L_c = {Lc(sg[a], math.log(q)):.4f}   direct = {direct:.4f}")
print(f"  zeta (q=1, a=0, with poles): the curve lam_min(Mz) crosses zero at L = {brentq(lambda L: float(np.linalg.eigvalsh(np.array(D['0.360']['Mz']) if False else np.array(D[min(keys,key=lambda k:abs(float(k)-L))]['Mz']))[0]), 0.32, 0.40):.3f}   (direct 0.3716)")
def first_n(Dd, field):
    for n in range(2, 400):
        p = next(q for q in range(2, n + 1) if n % q == 0); k = 0; m = n
        while m % p == 0: m //= p; k += 1
        if m != 1: continue                                      # prime powers only
        chi = int(pari.kronecker(Dd, n))
        w = chi if not field else 1 + chi                         # L(chi) alone weight chi(n); zeta_K weight 1 + chi(n)
        if w != 0: return n
rows = []
for Dd in [5, 8, 12, 13, 17, 21, 24, 28, 29, 33, 37, 40, 41, 44, 53, 56, 57, 60, -3, -4, -7, -8, -11, -15, -19, -20, -23, -24, -31, -35, -39, -40, -43, -47, -51, -52, -55, -56, -59]:
    a = 0 if Dd > 0 else 1; q = abs(Dd)
    r = dict(D=Dd, a=a, q=q, Lc_L=Lc(sg[a], math.log(q)), Lc_K=Lc(sh[a], math.log(q)), n_L=first_n(Dd, False), n_K=first_n(Dd, True)); rows.append(r)
print("\n  D   parity | L(chi) alone: first n, threshold 1/2 ln n, L_c(law), offset | zeta_K: first n, threshold, L_c(law), offset")
for r in rows:
    tL = 0.5 * math.log(r['n_L']); tK = 0.5 * math.log(r['n_K'])
    fm = lambda x: f"{x:6.3f}" if (x is not None and np.isfinite(x)) else "  >1.5"
    print(f" {r['D']:4d}  {'even' if r['a']==0 else 'odd '} | n={r['n_L']:2d} {tL:5.3f} {fm(r['Lc_L'])} {fm(r['Lc_L']-tL if r['Lc_L'] is not None and np.isfinite(r['Lc_L']) else None)} | n={r['n_K']:2d} {tK:5.3f} {fm(r['Lc_K'])} {fm(r['Lc_K']-tK if r['Lc_K'] is not None and np.isfinite(r['Lc_K']) else None)}")
json.dump(rows, open('nf_law.json', 'w'), indent=1)
