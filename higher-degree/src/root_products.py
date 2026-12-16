# Certified maxima g_R of the geometric mean of (q.y)^2 over the positive roots y of an irreducible root system R,
# for unit vectors q in the span of R (roadmap, Proposition 6.5(3) and Theorem 6.8).  As in src/e8_roots.py: on a Weyl
# chamber f(q) = (1/|R+|) sum log (q.y)^2 is concave, so for |q| <= 1 in the span, f(q) <= f(q0) + |P grad| - grad.q0
# at any interior point q0 of a chamber (P the projection onto the span); the Weyl group permutes the chambers.
# Run from higher-degree/:  python3 src/root_products.py -> results/etype/root_products.txt
import numpy as np, itertools
from scipy.optimize import minimize
from mpmath import mp, mpf, log as mlog, sqrt as msqrt, fsum, exp as mexp
mp.dps = 40
def e8():
    R = []
    for i, j in itertools.combinations(range(8), 2):
        for a, b in ((1, 1), (1, -1)):
            v = np.zeros(8); v[i] = a; v[j] = b; R.append(v)
    for s in itertools.product((1, -1), repeat=7):
        v = np.array((1,) + s) / 2
        if np.sum(v < 0) % 2 == 0: R.append(v)
    return np.array(R)
def system(name, n):
    if name == 'A':
        R = []
        for i, j in itertools.combinations(range(n + 1), 2):
            v = np.zeros(n + 1); v[i] = 1; v[j] = -1; R.append(v)
        return np.array(R)
    if name == 'D':
        R = []
        for i, j in itertools.combinations(range(n), 2):
            for b in (1, -1):
                v = np.zeros(n); v[i] = 1; v[j] = b; R.append(v)
        return np.array(R)
    E = e8()
    if n == 8: return E
    a = E[0]                                             # e1 + e2
    if n == 7: return np.array([y for y in E if abs(y @ a) < 1e-9])
    b = -next(y for y in E if abs(y @ a - 1) < 1e-9)     # a, b span an A2
    return np.array([y for y in E if abs(y @ a) < 1e-9 and abs(y @ b) < 1e-9])
def certify(R, seed=0, starts=400):
    U, S, Vt = np.linalg.svd(R); B = Vt[:np.sum(S > 1e-9)]   # orthonormal basis of the span (rows)
    Rc = R @ B.T                                         # roots in span coordinates
    f = lambda q: -np.mean(np.log((Rc @ (q / np.linalg.norm(q))) ** 2 + 1e-300))
    rng = np.random.default_rng(seed); best = None
    for _ in range(starts):
        r = minimize(f, rng.standard_normal(Rc.shape[1]), method='BFGS')
        if best is None or r.fun < best.fun: best = r
    # The certificate works in the ambient coordinates, where the roots are exact (entries in Z/2): f is concave on
    # each ambient chamber {q : sign(q.y) fixed}, the gradient lies in the span, and for q in the span with |q| <= 1
    # in the chamber of q0, f(q) <= f(q0) + grad.(q - q0) <= f(q0) + |grad| - grad.q0.  q0 need not lie in the span.
    q0 = (best.x / np.linalg.norm(best.x)) @ B
    q0 = [mpf(str(round(float(c), 12))) for c in q0]
    Y = [[mpf(str(c)) for c in y] for y in R]
    dots = [fsum(a * b for a, b in zip(y, q0)) for y in Y]
    assert min(abs(t) for t in dots) > mpf('1e-6')
    Ys = [y if t > 0 else [-c for c in y] for y, t in zip(Y, dots)]
    dots = [abs(t) for t in dots]; N = len(Y)
    f0 = fsum(2 * mlog(t) for t in dots) / N
    grad = [fsum(2 * y[i] / t for y, t in zip(Ys, dots)) / N for i in range(len(q0))]
    gnorm = msqrt(fsum(g * g for g in grad)); gq = fsum(g * c for g, c in zip(grad, q0))
    fmax = f0 + gnorm - gq
    return Rc.shape[1], N, float(np.exp(-best.fun)), float(mexp(fmax) * (1 + mpf(10) ** -9))
if __name__ == '__main__':
    out = open('results/etype/root_products.txt', 'w')
    def p(t): print(t, flush=True); out.write(t + '\n')
    p("# g_R = max over unit q in span(R) of prod_{y in R+} (q.y)^{2/|R+|}: numerical value and certified upper bound")
    p("# name rank |R+| g_numerical g_certified 1/g_certified")
    systems = [('E', 6), ('E', 7), ('E', 8)] + [('A', n) for n in range(1, 24)] + [('D', n) for n in range(4, 24)]
    for name, n in systems:
        r, N, g, gc = certify(system(name, n), starts=400 if n <= 12 else 120)
        p(f"{name}{n} {r} {N} {g:.10f} {gc:.10f} {1 / gc:.6f}")
