# Certified maximum of the geometric mean of (q.y)^2 over the 120 positive roots y of E8, on the unit sphere
# (roadmap, Proposition 6.5(3)).  On a Weyl chamber f(q) = (1/120) sum log (q.y)^2 is concave, so the tangent plane at
# any interior point q0 bounds it on the unit ball: max <= f(q0) + |grad f(q0)| - grad f(q0).q0 (evaluated in mpmath);
# by W-invariance this is the maximum on the sphere.  q0 comes from BFGS with random starts.
# Run from higher-degree/:  python3 src/e8_roots.py -> results/etype/e8_roots.txt
import numpy as np, itertools
from scipy.optimize import minimize
# E8 roots: +-e_i +- e_j and (+-1/2)^8 with an even number of minus signs; positive system = one of each +-pair
R = []
for i, j in itertools.combinations(range(8), 2):
    for a, b in ((1, 1), (1, -1)):
        v = np.zeros(8); v[i] = a; v[j] = b; R.append(v)
for s in itertools.product((1, -1), repeat=7):
    v = np.array((1,) + s) / 2
    if (np.sum(np.array(v) < 0)) % 2 == 0: R.append(v)
R = np.array(R); print("positive roots", len(R))
def f(q):
    q = q / np.linalg.norm(q); return -np.mean(np.log((R @ q) ** 2 + 1e-300))
rng = np.random.default_rng(0); best = None
for t in range(3000):
    r = minimize(f, rng.standard_normal(8), method='BFGS')
    if best is None or r.fun < best.fun: best = r
g8 = np.exp(-best.fun); print("g8 =", g8, " 1/g8 =", 1 / g8, " 1.5/g8 =", 1.5 / g8)
# D8 pairs only (a = 0) for comparison
D = R[:56]
fD = lambda q: -np.mean(np.log((D @ (q / np.linalg.norm(q))) ** 2 + 1e-300))
bD = min((minimize(fD, rng.standard_normal(8), method='BFGS') for _ in range(500)), key=lambda r: r.fun)
print("D8 pairs: 1/g =", np.exp(bD.fun), " 1.5/g =", 1.5 * np.exp(bD.fun))
# certified upper bound: tangent plane of the concave f(q) = (1/120) sum log(q.y)^2 at q0, signs chosen with q0.y > 0
from mpmath import mp, mpf, log as mlog, sqrt as msqrt, fsum, exp as mexp
mp.dps = 40
q0 = best.x / np.linalg.norm(best.x)
q0 = [mpf(str(round(float(c), 12))) for c in q0]
Y = [[mpf(str(c)) for c in y] for y in R]
dots = [fsum(a * b for a, b in zip(y, q0)) for y in Y]
assert min(abs(t) for t in dots) > mpf('1e-6')
Ys = [y if t > 0 else [-c for c in y] for y, t in zip(Y, dots)]
dots = [abs(t) for t in dots]
f0 = fsum(2 * mlog(t) for t in dots) / 120
grad = [fsum(2 * y[i] / t for y, t in zip(Ys, dots)) / 120 for i in range(8)]
gnorm = msqrt(fsum(g * g for g in grad)); gq = fsum(g * c for g, c in zip(grad, q0))
fmax = f0 + gnorm - gq
print("q0 norm", float(msqrt(fsum(c * c for c in q0))), " f(q0) =", float(f0), " certified max <=", float(fmax))
print("certified g8 <=", float(mexp(fmax)), "  =>  |Delta|^{1/12} >= 1.5/g8 >=", float(mpf('1.5') / mexp(fmax)))
