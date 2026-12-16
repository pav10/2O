# Principal codifferent, classical forms, L = Z^k + L_0 with k >= 1 and L_0 of rank n <= 17 without vectors of norm 1
# (roadmap, Theorem 6.8).  L_0 is E8, D12+, E7^2+, A15+, D8^2+, E8^2, D16+ or A11E6+ (Conway-Sloane, SPLAG Table 16.7).
#  * Counts: T_1 = k unit squares; T_2 as in Proposition 6.5(1); for l = 3, 4, 5 every M in S_l(L) has rank <= 5 and is
#    a sum of squares of vectors of L (Mordell-Ko), so #T_l <= #S_l(Z^k) + the number of multisets of +-classes of
#    vectors of L, with norms summing to l, that contain a vector with nonzero L_0 component.  The theta series of L_0
#    gives its numbers of vectors of norm <= 5.
#  * Divisor factor: Lemma 6.2 with the character bound; prime norms >= 2k+1 (odd), >= k+1 (even) from Z^k, and
#    >= a+1 from a subsystem A_a of the roots of L_0 (Proposition 6.5(4)).
#  * Lower bound: max(d, (d/k) rho_k, (d/n_c)/g_c) over the components c of the root system of L_0, with g_c certified
#    in results/etype/root_products.txt.
#  * Lemma 6.3 with the window iteration of Section 6.
# Run from higher-degree/:  python3 src/zk_general.py  -> results/etype/zk_general.txt
import sys, math
sys.path.insert(0, 'src')
import zd_principal as Z, zk_lattice as ZK, large_min as LM, amgm
from fractions import Fraction as Fr
from collections import Counter
from mpmath import mp, mpf, log, sqrt, ceil, pi as mpi
ZK.EVENSUB = True
LMAXT = 5
def L0counts(n, t):
    """N_b(L0), b = 0..LMAXT, for a unimodular L0 of rank n, min >= 2, with a_2 = t (theta parameter)."""
    B = LM.theta_basis(n, LMAXT + 1)
    a = [1, -2 * n] + ([t] if len(B) > 2 else [])
    assert len(B) <= 3
    return [sum(a[j] * B[j][b] for j in range(len(B))) for b in range(LMAXT + 1)]
def Zk_counts(k):
    th = [0] * (LMAXT + 1); t1 = [0] * (LMAXT + 1)
    for x in range(-3, 4):
        if x * x <= LMAXT: t1[x * x] += 1
    th = [1] + [0] * LMAXT
    for _ in range(k):
        th = LM._mul(th, t1, LMAXT + 1)
    return th
def parts(l, mx=None):
    if mx is None: mx = l
    if l == 0: yield []; return
    for a in range(min(l, mx), 0, -1):
        for r in parts(l - a, a): yield [a] + r
def Tcount(k, NL0, l):
    """Bound for #S_l(Z^k + L0), classical: S_l(Z^k) + #multisets of +-classes of vectors of L with norms summing to l
    that contain a vector with nonzero L0 component (Mordell-Ko: rank <= 5 classical psd = sum of squares)."""
    Nz = Zk_counts(k)
    Nall = [sum(Nz[a] * NL0[n - a] for a in range(n + 1)) for n in range(LMAXT + 1)]
    def ms(N):
        tot = 0
        for P in parts(l):
            c = 1
            for n, e in Counter(P).items(): c *= math.comb(N[n] // 2 + e - 1, e)
            tot += c
        return tot
    return Z.Ncount(1, k, l) + ms(Nall) - ms(Nz)
def hbar2(d, qo, qe, l, X):
    """Lemma 6.2 (m(K) = 1) with prime norms >= qo (odd), >= qe (even); principal primes not above 2."""
    seq = [q for q, p, f in Z.PP if q >= (qe if p == 2 else qo) for _ in range(d // f)]
    q1 = min(seq); x = 1 / mpf(q1); L0 = sorted(q for q in seq if Z.PF[q][0] != 2) + [2 ** d]
    def hc(Y):
        def P0(n0):
            out = mpf(1)
            for j in range(n0): out *= (1 + 1 / mpf(L0[j])) if L0[j] <= L0[0] ** 2 else (1 + x)
            return out
        kk = int(math.floor(float(log(mpf(Y)) / log(mpf(q1))) + 1e-12)) if Y >= q1 else 0
        best = P0(min(l - 1, kk))
        for n0 in range(0, min(l - 2, kk - 2) + 1):
            n1 = kk - n0; best = max(best, P0(n0) * ZK.EVEN(x, n1))
        return best
    X = max(mpf(X), mpf(1)); best = hc(X) / sqrt(X); j = int(math.floor(float(log(X) / log(mpf(q1))))) + 1
    while True:
        Y = mpf(q1) ** j; best = max(best, hc(Y) / sqrt(Y))
        if ((1 + 1 / mpf(q1)) / sqrt(mpf(q1))) ** j < best: break
        j += 1
    return sqrt(X) * best
LOGD1 = None
def excl(d, k, R, T, D, qo, qe):
    X = lambda l: (mpf(l) / d) ** d * D
    up = lambda v: Fr(int(ceil(v * (1 + mpf(10) ** -30))))
    def fac(l, n):
        if LOGD1 is None or n == 0: return mpf(1)
        return min(mpf(1), mpf(amgm.factor(d, l, LOGD1, n)[0]) + mpf(10) ** -12)
    G2 = math.comb(k, 2)
    Rw = Z.rows(d); s = (-1) ** d; r = len(Rw[0])
    U = [Fr(k), Fr(k * (1 + 2 ** d) + k * (k - 1) + R // 2) + (up(G2 * fac(2, G2) * X(2) * hbar2(d, qo, qe, 2, X(2))) if G2 else 0)]
    for l in range(3, r + 1): U.append(up(T[l] * fac(l, T[l]) * X(l) * hbar2(d, qo, qe, l, X(l))))
    Ux = {n: up(T[n] * fac(n, T[n]) * X(n) * hbar2(d, qo, qe, n, X(n))) for n in T if n > r}
    c = [s * Rw[0][j] * U[j] for j in range(r)]
    A, b = [], []
    for i in range(r):
        e = [Fr(0)] * r; e[i] = Fr(1); A.append(e); b.append(Fr(1))
    for n in range(r + 1, Z.LMAX + 1):
        A.append([-Rw[n][j] * U[j] for j in range(r)]); b.append(Fr(0))
        if n in Ux: A.append([Rw[n][j] * U[j] for j in range(r)]); b.append(Ux[n])
    v = Z.simplex_max(c, A, b)
    return mpf(v.numerator) / v.denominator < D ** mpf(1.5) / (4 * mpi ** 2) ** d
def run(d, k, R, T, low, qo, qe):
    global LOGD1
    t0 = d * math.log(low); ex = lambda t: excl(d, k, R, T, mp.e ** t, qo, qe)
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
# 1/g_c (certified, rounded down to 6 digits), rank, and the largest a with A_a inside the component
INVG = {'E6': 6.529248, 'E7': 8.402208, 'E8': 10.541520, 'A11': 11.996824, 'A15': 17.596616, 'D8': 9.072084, 'D12': 15.037432, 'D16': 21.169170}
RK = {'E6': 6, 'E7': 7, 'E8': 8, 'A11': 11, 'A15': 15, 'D8': 8, 'D12': 12, 'D16': 16}
AS = {'E6': 5, 'E7': 7, 'E8': 8, 'A11': 11, 'A15': 15, 'D8': 7, 'D12': 11, 'D16': 15}
# rank, components, theta parameter a_2 (N_2(L_0) = base + a_2 for n >= 16)
LAT = {'E8': (8, ['E8'], 0), 'D12+': (12, ['D12'], 0), 'E7^2+': (14, ['E7'], 0), 'A15+': (15, ['A15'], 0),
       'D8^2+': (16, ['D8'], 0), 'E8^2': (16, ['E8'], 256), 'D16+': (16, ['D16'], 256), 'A11E6+': (17, ['A11', 'E6'], 0)}
if __name__ == '__main__':
    out = open('results/etype/zk_general.txt', 'w')
    def p(t): print(t, flush=True); out.write(t + '\n')
    p("# Classical forms, principal codifferent, L = Z^k + L_0, rank L_0 <= 17 (src/zk_general.py).  N_b(L_0) for b <= 5,")
    p("# prime norms >= q_odd/q_even, the lower bound, and the result: EXCLUDED = Siegel's identity fails at the lower bound.")
    degs = [int(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else range(14, 20)
    for d in degs:
        for name, (n, comps, t) in LAT.items():
            k = d - n
            if k < 1: continue
            a = max(AS[c] for c in comps)
            qo, qe = max(2 * k + 1, a + 1), max(k + 1, a + 1)
            low = max(d, (d / k) * math.exp(Z.logL(k, [], [])) if k > 1 else d, max((d / RK[c]) * INVG[c] for c in comps) * (1 - 1e-6))
            NL = [1, 0, 240, 0, 2160, 0] if n == 8 else L0counts(n, t)
            assert NL[1] == 0 and NL[2] == {'E8': 240, 'D12+': 264, 'E7^2+': 252, 'A15+': 240, 'D8^2+': 224, 'E8^2': 480, 'D16+': 480, 'A11E6+': 204}[name]
            T = {l: Tcount(k, NL, l) for l in range(3, LMAXT + 1)}
            res = run(d, k, NL[2], T, low, qo, qe)
            p(f"d={d} k={k:2d} L_0={name:7s} N(L_0)={NL[2:]} #T_3..5<={[T[l] for l in (3, 4, 5)]} q>={qo}/{qe} lower {low:.3f}: {res}")
