# Numerical exploration (not rigorous): maximise nu = Var(theta) over theta in R^9 subject to necessary conditions.
import numpy as np, itertools, sys
from scipy.optimize import minimize
d = 9
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
Ps = [(0, 0, 0)] + [(0, 1, a) for a in range(-14, 15)] + [(1, a, b) for a in range(-12, 13) for b in range(-30, 31, 2)]
Ps = [np.array(p, float) for p in Ps]                    # P(t) = p0 t^3 + p1 t^2 + p2 t (+ t if p0=p1=0: degree 1)
def vals(th, p):
    if p[0] == 0 and p[1] == 0: return th
    if p[0] == 0: return th**2 + p[2] * th
    return th**3 + p[1] * th**2 + p[2] * th
Qs = [np.poly1d([1, -k]) for k in range(-12, 13)] + [np.poly1d([1, a, b]) for a in range(-8, 9) for b in range(-16, 17)]
Qs += [np.poly1d([1, a, b, c]) for a in range(-3, 4) for b in range(-4, 5) for c in range(-3, 4) if c != 0]
Qs += [np.poly1d([1, a, b, c, e]) for a in range(-2, 3) for b in range(-4, 5) for c in range(-2, 3) for e in (-1, 1)]
B = 40.0
def smax(v): return np.log(np.sum(np.exp(B * (v - v.max())))) / B + v.max()
def cons(th):
    nu = th.var(); out = []
    for p in Ps:
        v = vals(th, p)
        tgt = min(1.5 * nu, nu + 0.75) if (p[0] == 0 and p[1] == 0) else nu   # mode X for x1 itself
        out.append(v.mean() - (-smax(-v)) + 1 - tgt)
        out.append(smax(v) + 1 - v.mean() - tgt)
        out.append(v.var() - nu)                           # shortest vector
    for q in Qs: out.append(np.sum(np.log(np.abs(q(th)) + 1e-300)))   # |Res| >= 1
    dd = th[:, None] - th[None, :]; iu = np.triu_indices(d, 1)
    out.append(np.sum(np.log(dd[iu]**2 + 1e-300)) - 9 * np.log(14.0))  # disc > 14^9
    return np.array(out)
best = (0, None)
for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 20):
    th0 = np.sort(rng.normal(0, rng.uniform(1, 3), d)) + rng.uniform(0, 1)
    r = minimize(lambda t: -t.var(), th0, constraints=[{'type': 'ineq', 'fun': cons}], method='SLSQP', bounds=[(-9, 10)] * d, options={'maxiter': 400})
    if r.success or True:
        c = cons(r.x)
        if np.all(np.isfinite(c)) and c.min() > -1e-6 and r.x.var() > best[0]: best = (r.x.var(), np.sort(r.x))
print("max nu found:", best[0]); print("config:", np.round(best[1] - best[1].mean(), 3) if best[1] is not None else None)
