import numpy as np, itertools, math
from numpy.polynomial import polynomial as Pn
base = np.array([-5.037, -0.811, -0.762, -0.721, 0.187, 0.241, 0.911, 0.955, 5.037])
rng = np.random.default_rng(1); found = {}
for trial in range(200000):
    th = base * rng.uniform(0.85, 1.05) + rng.normal(0, 0.25, 9) + rng.uniform(0, 1)
    c = np.round(np.poly(th)).astype(np.int64)
    if abs(c[0]) != 1: continue
    r = np.roots(c)
    if np.max(np.abs(r.imag)) > 1e-7: continue
    r = np.sort(r.real); nu = r.var(); tau = r.mean()
    if nu < 4.5: continue
    # downspread rungs (exact integer parts) and quadratic filter t^2 + a t (+b) from notes Lemma quadfilter
    n1 = math.ceil(r[0]) - 1; n2 = math.floor(r[-1]) + 1
    if tau - n1 < nu or n2 - tau < nu: continue
    key = tuple(c)
    if key not in found:
        found[key] = nu
print(len(found), "real-rooted integer nonic polynomials with Var >= 4.5 passing the downspread rungs")
for k, v in sorted(found.items(), key=lambda kv: -kv[1])[:8]: print(round(v, 3), list(k))
