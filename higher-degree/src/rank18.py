# Degrees 18 and 19, principal codifferent, classical forms: the lattices built from the four odd unimodular lattices
# L_0 of rank 18 without vectors of norm 1, A9^2+, D6^3+, A17A1+, D10E7A1+ (Chenevier, arXiv:2410.18788, Table 1.2:
# there are 4; src/rank18_search.gp finds four with distinct root systems).  Roadmap, Theorem 6.10.
#  * d = 19, L = Z + L_0: the programme of src/zk_general.py (m(K) = 1).
#  * d = 18, L = L_0, m(K) = 2, r_18 = 4: T_2 and T_3 are exact squares of units (Theorem 6.7); T_4, T_5, T_6 are bounded
#    by multisets of vectors of L_0 (Mordell-Ko), with the divisor factor of Lemma 6.2 for m(K) = 2: at most l - 2
#    principal prime factors, at most l - 3 if there are non-principal ones, and the character bound.
#  * Prime norms: A_a in the roots gives > a; D_n in the roots gives >= 2n - 1 for odd norms (Lemma 6.9).
#  * Lower bounds: (d/n_R)/g_R (results/etype/root_products.txt) and d/m(K).
# Run from higher-degree/:  python3 src/rank18.py  -> results/etype/rank18_exclusion.txt
import sys, math
sys.path.insert(0, 'src')
import zd_principal as Z, zk_lattice as ZK, zk_general as G, large_min as LM, amgm
from fractions import Fraction as Fr
from collections import Counter
from mpmath import mp, mpf, log, sqrt, ceil, pi as mpi
INVG = {'A9': 9.311985, 'A17': 20.478616, 'D6': 6.199977, 'D10': 12.026892, 'E7': 8.402208}
RK = {'A9': 9, 'A17': 17, 'D6': 6, 'D10': 10, 'E7': 7}
QODD = {'A9': 10, 'A17': 18, 'D6': 11, 'D10': 19, 'E7': 8}      # odd prime norms >= (A_a: a+1; D_n: 2n-1)
QEVEN = {'A9': 10, 'A17': 18, 'D6': 6, 'D10': 10, 'E7': 8}      # all prime norms >= (A_a: a+1; D_n: n)
LAT = {'A9^2+': (['A9'], 0), 'D6^3+': (['D6'], 0), 'A17A1+': (['A17'], 128), 'D10E7A1+': (['D10', 'E7'], 128)}
LMX = 6
def L0counts(t):
    B = LM.theta_basis(18, LMX + 1); a = [1, -36, t]
    return [sum(a[j] * B[j][b] for j in range(3)) for b in range(LMX + 1)]
def mcount(N, l, m=2):
    """#S_l(L_0), min L_0 = m: multisets of +-classes with norms (>= m) summing to l."""
    tot = 0
    for P in G.parts(l):
        if min(P) < m: continue
        c = 1
        for n, e in Counter(P).items(): c *= math.comb(N[n] // 2 + e - 1, e)
        tot += c
    return tot
def hbar_m2(d, qo, qe, l, X, m=2):
    seq = [q for q, p, f in Z.PP if q >= (qe if p == 2 else qo) for _ in range(d // f)]
    q1 = min(seq); x = 1 / mpf(q1)
    def hc(Y):
        kk = int(math.floor(float(log(mpf(Y)) / log(mpf(q1))) + 1e-12)) if Y >= q1 else 0
        best = (1 + x) ** min(l - m, kk)
        for n0 in range(0, min(l - m - 1, kk - 2) + 1):
            best = max(best, (1 + x) ** n0 * ZK.EVEN(x, kk - n0))
        return best
    X = max(mpf(X), mpf(1)); best = hc(X) / sqrt(X); j = int(math.floor(float(log(X) / log(mpf(q1))))) + 1
    while True:
        Y = mpf(q1) ** j; best = max(best, hc(Y) / sqrt(Y))
        if ((1 + 1 / mpf(q1)) / sqrt(mpf(q1))) ** j < best: break
        j += 1
    return sqrt(X) * best
LOGD1 = None
def excl18(N, D, qo, qe, d=18, m=2):
    """Siegel's identity for L = L_0 of minimum m = m(K) >= 2, r = r_d unknown layers: T_l = 0 for l < m, T_m and
    T_{m+1} exact (N_l/2 unit squares), T_l for m+2 <= l <= 6 bounded by multisets of vectors (Mordell-Ko) with the
    divisor factor; layers r < l <= 6 also give upper bounds.  For d <= 23 (r = 4, m = 2) this is the original form."""
    X = lambda l: (mpf(l) / d) ** d * D
    up = lambda v: Fr(int(ceil(v * (1 + mpf(10) ** -30))))
    def fac(l, n):
        if LOGD1 is None or n == 0: return mpf(1)
        return min(mpf(1), mpf(amgm.factor(d, l, LOGD1, n)[0]) + mpf(10) ** -12)
    Rw = Z.rows(d); s = (-1) ** d; r = len(Rw[0]); assert r <= LMX
    T = {l: mcount(N, l, m) for l in range(m + 2, LMX + 1)}
    def layer(l):
        if l < m: return Fr(0)
        if l <= m + 1: return Fr(N[l] // 2)
        return up(T[l] * fac(l, T[l]) * X(l) * hbar_m2(d, qo, qe, l, X(l), m))
    U = [layer(j + 1) for j in range(r)]
    Ux = {n: layer(n) for n in range(r + 1, LMX + 1)}
    keep = [j for j in range(r) if j + 1 >= m]
    c = [s * Rw[0][j] * U[j] for j in keep]; A, b = [], []
    for i in range(len(keep)):
        e = [Fr(0)] * len(keep); e[i] = Fr(1); A.append(e); b.append(Fr(1))
    for n in range(r + 1, Z.LMAX + 1):
        A.append([-Rw[n][j] * U[j] for j in keep]); b.append(Fr(0))
        if n in Ux: A.append([Rw[n][j] * U[j] for j in keep]); b.append(Ux[n])
    v = Z.simplex_max(c, A, b)
    return mpf(v.numerator) / v.denominator < D ** mpf(1.5) / (4 * mpi ** 2) ** d
def run18(N, low, qo, qe, d=18):
    global LOGD1
    t0 = d * math.log(low); ex = lambda t: excl18(N, mp.e ** t, qo, qe)
    LOGD1 = None; lo, hi = t0, d * math.log(300.0)
    if not ex(hi): return 'fails at 300'
    for _ in range(40):
        mid = (lo + hi) / 2
        if ex(mid): hi = mid
        else: lo = mid
    while True:
        LOGD1 = hi
        if ex(t0): LOGD1 = None; return 'EXCLUDED'
        lo_, hi_ = t0, hi
        for _ in range(40):
            mid = (lo_ + hi_) / 2
            if ex(mid): hi_ = mid
            else: lo_ = mid
        if hi_ > hi - 1e-7 * d: LOGD1 = None; return f'upper {math.exp(hi_ / d):.3f}'
        hi = hi_
if __name__ == '__main__':
    out = open('results/etype/rank18_exclusion.txt', 'w')
    def p(t): print(t, flush=True); out.write(t + '\n')
    p("# Classical forms, principal codifferent, L = L_0 (d = 18) and Z + L_0 (d = 19) for the four rank-18 lattices L_0")
    p("# without norm-1 vectors (src/rank18.py).  N_b(L_0) for b <= 6, prime norms >= q_odd/q_even, lower bound, result.")
    for name, (comps, t) in LAT.items():
        N = L0counts(t)
        assert N[1] == 0 and N[2] == {'A9^2+': 180, 'D6^3+': 180, 'A17A1+': 308, 'D10E7A1+': 308}[name]
        qo, qe = max(QODD[c] for c in comps), max(QEVEN[c] for c in comps)
        for d in (18, 19):
            m = 2 if d == 18 else 1
            low = max(d / m, max((d / RK[c]) * INVG[c] for c in comps) * (1 - 1e-6))
            if d == 18:
                res = run18(N, low, qo, qe)
            else:
                T = {l: G.Tcount(1, N[:6], l) for l in range(3, 6)}
                res = G.run(19, 1, N[2], T, low, max(3, qo), max(2, qe))
            p(f"d={d} L={'Z+' if d == 19 else ''}{name:9s} N(L_0)={N[2:]} q>={qo}/{qe} lower {low:.3f}: {res}")
