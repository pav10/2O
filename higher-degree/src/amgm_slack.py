# Heuristic measurement of the AM-GM loss N(nu) <= (l/d)^d in the top layers of the linear programme (roadmap, Remark
# after Table 2).  For nu = delta_0 w^t M w we have N(nu) = prod_s u_s^t M u_s, u_s the rows of the orthogonal matrix
# E (src/cyclo_basis.gp).  We sample M with unit diagonal of size l x l (the family that dominates #S_l for all forms),
# off-diagonal entries in {0, +-1/2} conditioned on M >= 0, a random support of size l and random signs, and report
# log10 of the mean, median and maximum of N(nu)/(l/d)^d, for the field and for a Haar-random orthogonal matrix.
# This is a computed diagnostic, not a bound: the sampler is not uniform on S_l.  Run from higher-degree/.
import numpy as np
rng = np.random.default_rng(1)
def sample_M(k, n):
    out, vals, iu = [], np.array([-.5, 0, .5]), np.triu_indices(k, 1)
    while len(out) < n:
        A = np.eye(k); A[iu] = rng.choice(vals, size=len(iu[0])); A = np.triu(A) + np.triu(A, 1).T
        if np.linalg.eigvalsh(A)[0] > -1e-12: out.append(A)
    return out
def stats(E, l, Ms):
    d = E.shape[0]; logs = []
    for A in Ms:
        I = rng.choice(d, size=l, replace=False); U = E[:, I] * rng.choice([-1, 1], size=l)
        y = np.einsum('si,ij,sj->s', U, A, U)
        logs.append(np.sum(np.log(np.maximum(y, 1e-300))) - d * np.log(l / d))
    logs = np.array(logs) / np.log(10); m = logs.max()
    return np.log10(np.mean(10 ** (logs - m))) + m, np.median(logs), m
print("# log10 of N(nu)/(l/d)^d over 4000 sampled M: mean, median, max")
for d in (30, 33):
    E = np.loadtxt(f"results/etype/amgm/E{d}.txt"); H = np.linalg.qr(rng.standard_normal((d, d)))[0]
    for l in (5, 6):
        Ms = sample_M(l, 4000)
        f = stats(E, l, Ms); h = stats(H, l, Ms)
        print(f"d={d} l={l}  field Q(zeta_{2*d+1})^+: {f[0]:6.2f} {f[1]:6.2f} {f[2]:6.2f}   Haar: {h[0]:6.2f} {h[1]:6.2f} {h[2]:6.2f}", flush=True)
