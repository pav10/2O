# Principal codifferent with twisted trace lattice L = Z^k + L_0, 1 <= k < d, min L_0 >= 2, in degrees with r_d = 2
# (roadmap, Proposition 6.6).  Norm-2 vectors of L (x) N are either in Z^k (x) N or pure y (x) n with y a root of L_0
# (Kitaoka: L_0 (x) N is of E-type, min L_0 (x) N = min L_0 min N), and the root elements delta_0 x_y^2 are squares of
# units by Lemma 8.2.  So a_2 <= k(1 + 2^d) + k(k-1) + R/2 + G X_2 h, where R = #roots of L_0 and G = binom(k,2)
# (classical) or 3 binom(k,2) (all forms) elements delta_0(w_i^2 + c w_i w_j + w_j^2) need the general bound.
# The lower bound is Remark 4.5: |Delta|^{1/d} >= (d/k) rho_k (rho_1 := 1).  Run from higher-degree/:
#   python3 src/zk_lattice.py  -> results/etype/zk_lattice.txt
import sys, math
sys.path.insert(0, 'src')
import zd_principal as Z
import amgm
LOGD1 = None      # Lemma 6.3 for |Delta| <= e^LOGD1 (window iteration below)
from fractions import Fraction as Fr
from mpmath import mpf, mp, log, sqrt, pi as mpi, ceil

def seq_k(d, k):
    """prime-ideal norms allowed by Lemma 4.2(4) applied to the k orthonormal units: >= 2k+1 odd, >= k+1 even."""
    return [q for q, p, f in Z.PP if q >= (k + 1 if p == 2 else 2 * k + 1) for _ in range(d // f)]
def hclass_k(d, k, l, Y):
    """Lemma 6.2 with q1 = least admissible norm and the principal primes not above 2 (Corollary 8.3, m(K) = 1)."""
    seq = seq_k(d, k); q1 = min(seq); x = 1 / mpf(q1)
    L0 = sorted(q for q in seq if Z.PF[q][0] != 2) + [2 ** d]
    def P0(n0):
        out = mpf(1)
        for j in range(n0):
            if L0[j] > L0[0] ** 2: out *= (1 + x)            # fall back to the crude factor
            else: out *= 1 + 1 / mpf(L0[j])
        return out
    kk = int(math.floor(float(log(mpf(Y)) / log(mpf(q1))) + 1e-12)) if Y >= q1 else 0
    best = P0(min(l - 1, kk))
    for n0 in range(0, min(l - 2, kk - 2) + 1):
        n1 = kk - n0; best = max(best, P0(n0) * ((1 + x) ** n1 - n1 * x))
    return best
def hbar_k(d, k, l, X):
    q1 = min(seq_k(d, k)); X = max(mpf(X), mpf(1)); best = hclass_k(d, k, l, X) / sqrt(X); j = int(math.floor(float(log(X) / log(mpf(q1))))) + 1
    while True:
        Y = mpf(q1) ** j; best = max(best, hclass_k(d, k, l, Y) / sqrt(Y))
        if ((1 + 1 / mpf(q1)) / sqrt(mpf(q1))) ** j < best: break
        j += 1
    return sqrt(X) * best
def excluded(d, k, R, mode, D):
    G = math.comb(k, 2) * (1 if mode == 1 else 3)
    X2 = (mpf(2) / d) ** d * D
    phi = mpf(1) if (LOGD1 is None or G == 0) else min(mpf(1), mpf(amgm.factor(d, 2, LOGD1, G)[0]) + mpf(10) ** -12)
    U2 = Fr(k * (1 + 2 ** d) + k * (k - 1) + R // 2) + (Fr(int(ceil(G * phi * X2 * hbar_k(d, k, 2, X2) * (1 + mpf(10) ** -30)))) if G else 0)
    Rw = Z.rows(d); s = (-1) ** d
    assert len(Rw[0]) == 2
    # maximise s(R01 a1 + R02 a2) over 0 <= a1 <= k, 0 <= a2 <= U2, a_n >= 0 for n > 2 (exact LP)
    c = [s * Rw[0][0] * k, s * Rw[0][1] * U2]
    A, b = [[Fr(1), Fr(0)], [Fr(0), Fr(1)]], [Fr(1), Fr(1)]
    for n in range(3, Z.LMAX + 1):
        A.append([-Rw[n][0] * k, -Rw[n][1] * U2]); b.append(Fr(0))
    v = Z.simplex_max(c, A, b)
    return mpf(v.numerator) / v.denominator < D ** mpf(1.5) / (4 * mpi ** 2) ** d
def lower(d, k):
    return d if k == 1 else (d / k) * math.exp(Z.logL(k, [], []))
def threshold(d, k, R, mode):
    """None if the programme fails on [lower^d, oo); otherwise the final upper bound, iterating Lemma 6.3 over the
    window [lower^d, D_hi] as in Section 6 (the factor is valid for |Delta| <= D_hi; above D_hi the programme fails)."""
    global LOGD1
    t0 = d * math.log(lower(d, k)); LOGD1 = None
    def bis(lo, hi):
        for _ in range(50):
            mid = (lo + hi) / 2
            if excluded(d, k, R, mode, mp.e ** mid): hi = mid
            else: lo = mid
        return hi
    if excluded(d, k, R, mode, mp.e ** t0): return None
    hi = bis(t0, d * math.log(10 ** 4))
    while True:
        LOGD1 = hi
        if excluded(d, k, R, mode, mp.e ** t0): LOGD1 = None; return None
        new = bis(t0, hi)
        if new > hi - 1e-7 * d: LOGD1 = None; return math.exp(hi / d)
        hi = new
if __name__ == '__main__' and len(sys.argv) == 1:
    out = open('results/etype/zk_lattice.txt', 'w')
    def p(t): print(t, flush=True); out.write(t + '\n')
    p("# Principal codifferent, L = Z^k + L_0 (min L_0 >= 2), r_d = 2: lower bound (d/k) rho_k against Siegel's identity with")
    p("# a_1 <= k and a_2 <= k(1+2^d) + k(k-1) + R/2 + G X_2 h (src/zk_lattice.py).  EXCLUDED: fails at the lower bound.")
    for d, k, name, R in ((9, 1, 'Z+E8', 240), (10, 2, 'Z^2+E8', 240), (11, 3, 'Z^3+E8', 240),
                          (13, 5, 'Z^5+E8', 240), (13, 1, 'Z+D12+', 264)):
        res = []
        for mode in (1, 2):
            t = threshold(d, k, R, mode)
            res.append('EXCLUDED' if t is None else f'upper {t:.3f}')
        p(f"d={d:2d} L={name:8s} lower bound {lower(d, k):7.3f} | classical: {res[0]:14s} | all forms: {res[1]}")

# ---------- r_d = 3 (classical forms): T_3 for L = Z^k + L_0 ----------
# Norm-3 tensors x = x_1 + x_2 in (Z^k (x) N) + (L_0 (x) N), N integral: |x_2|^2 in {0, 2, 3}.  |x_2|^2 = 2: x_2 = y (x) n with
# y a root, and x_1 = e_i (x) n' with B(n, n') in {0, +-1}: 3k R/2 elements.  |x_2|^2 = 3: x_1 = 0 and x_2 = y (x) n with
# |y|^2 = 3 (a rank-2 tensor in L_0 (x) N has norm >= 2 + 2 when N is integral): R3/2 elements.  |x_2| = 0: S_3(Z^k).
from scipy.special import roots_genlaguerre
import numpy as np
def lower0(d):
    """|Delta|^{1/d} >= 1/c_d(0) when the roots of L contain e_i +- e_j for an orthonormal frame (D_d): the maximum
    of prod_{i<j} |t_i - t_j| on the simplex is at 0 and the zeros of L_{d-1}^{(1)} (Stieltjes, alpha = -1)."""
    z, _ = roots_genlaguerre(d - 1, 1.0); t = np.concatenate([[0.0], np.sort(z)]); t /= t.sum()
    i, j = np.triu_indices(d, 1)
    logc = (2.0 / (d * (d - 1))) * np.sum(np.log(np.abs(t[i] - t[j]))) + 1e-9
    return math.exp(-logc)
def hclass_m(d, qodd, qeven, l, Y, m):
    """Lemma 6.2 for m(K) = m: beta in T_l is a product of at most l - m non-units (Lemma 8.2); primes of norm >= qodd
    (odd) or >= qeven (even).  No restriction on primes above 2 is used."""
    seq = [q for q, p, f in Z.PP if q >= (qeven if p == 2 else qodd) for _ in range(d // f)]
    q1 = min(seq); x = 1 / mpf(q1)
    kk = int(math.floor(float(log(mpf(Y)) / log(mpf(q1))) + 1e-12)) if Y >= q1 else 0
    best = (1 + x) ** min(l - m, kk)
    for n0 in range(0, min(l - m - 1, kk - 2) + 1):
        n1 = kk - n0; best = max(best, (1 + x) ** n0 * ((1 + x) ** n1 - n1 * x))
    return best, q1
def hbar_m(d, qodd, qeven, l, X, m):
    X = max(mpf(X), mpf(1)); h, q1 = hclass_m(d, qodd, qeven, l, X, m); best = h / sqrt(X); j = int(math.floor(float(log(X) / log(mpf(q1))))) + 1
    while True:
        Y = mpf(q1) ** j; best = max(best, hclass_m(d, qodd, qeven, l, Y, m)[0] / sqrt(Y))
        if ((1 + 1 / mpf(q1)) / sqrt(mpf(q1))) ** j < best: break
        j += 1
    return sqrt(X) * best
def excluded3(d, k, R, R3, D, qodd, qeven):
    """Classical forms, r_d = 3, L = Z^k + L_0 (k = 0 allowed: then m(K) = 2, T_1 = {}, T_2 = R/2 unit squares)."""
    m = 1 if k else 2
    X = lambda l: (mpf(l) / d) ** d * D
    up = lambda v: Fr(int(ceil(v * (1 + mpf(10) ** -30))))
    def fac(l, n):
        if LOGD1 is None or n == 0: return mpf(1)
        return min(mpf(1), mpf(amgm.factor(d, l, LOGD1, n)[0]) + mpf(10) ** -12)
    G2 = math.comb(k, 2)
    U1 = Fr(k)
    U2 = Fr(k * (1 + 2 ** d) + k * (k - 1) + R // 2) + (up(G2 * fac(2, G2) * X(2) * hbar_m(d, qodd, qeven, 2, X(2), m)) if G2 else 0)
    N3 = (Z.Ncount(1, k, 3) if k else 0) + 3 * k * (R // 2) + R3 // 2
    U3 = up(N3 * fac(3, N3) * X(3) * hbar_m(d, qodd, qeven, 3, X(3), m))
    Rw = Z.rows(d); s = (-1) ** d; assert len(Rw[0]) == 3
    Us = [U1, U2, U3]; keep = [j for j in range(3) if Us[j] > 0]
    c = [s * Rw[0][j] * Us[j] for j in keep]
    A, b = [], []
    for i, j in enumerate(keep):
        e = [Fr(0)] * len(keep); e[i] = Fr(1); A.append(e); b.append(Fr(1))
    for n in range(4, Z.LMAX + 1):
        A.append([-Rw[n][j] * Us[j] for j in keep]); b.append(Fr(0))
    v = Z.simplex_max(c, A, b)
    return mpf(v.numerator) / v.denominator < D ** mpf(1.5) / (4 * mpi ** 2) ** d
def threshold3(d, k, R, R3, lowb, qodd, qeven):
    global LOGD1
    t0 = d * math.log(lowb); LOGD1 = None
    ex = lambda t: excluded3(d, k, R, R3, mp.e ** t, qodd, qeven)
    def bis(lo, hi):
        for _ in range(50):
            mid = (lo + hi) / 2
            if ex(mid): hi = mid
            else: lo = mid
        return hi
    if ex(t0): return None
    hi = bis(t0, d * math.log(10 ** 4))
    while True:
        LOGD1 = hi
        if ex(t0): LOGD1 = None; return None
        new = bis(t0, hi)
        if new > hi - 1e-7 * d: LOGD1 = None; return math.exp(hi / d)
        hi = new
if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'r3':
    out = open('results/etype/zk_lattice_r3.txt', 'w')
    def p(t): print(t, flush=True); out.write(t + '\n')
    p("# Classical forms, principal codifferent, r_d = 3: L = Z^k + L_0 with roots R and norm-3 vectors R3 of L_0 (src/zk_lattice.py r3).")
    # Z^4 + E8: units of Z^4 give primes >= 9 (odd), >= 5 (even); D12+: the 11 units x_{e_1+e_j} differ by units: >= 12.
    for d, k, name, R, R3, lowb, qo, qe in ((12, 4, 'Z^4+E8', 240, 0, (12 / 4) * math.exp(Z.logL(4, [], [])), 9, 5),
                                            (12, 0, 'D12+', 264, 2048, lower0(12), 13, 16)):
        t = threshold3(d, k, R, R3, lowb, qo, qe)
        p(f"d={d} L={name:7s} lower bound {lowb:7.3f} | classical: " + ("EXCLUDED" if t is None else f"upper {t:.3f}"))

# ---------- Z^k + E8 in degree 12 (classical): T_4 and the sharper prime-ideal norms ----------
import itertools
def joint_count(k, trA):
    """#{(A, c)}: A integral psd k x k with positive... (any) diagonal and Tr A = trA, c in Z^k, [[A, c], [c^t, 1]] psd.
    These are the Gram data of (n_1, ..., n_k, n) with Q(n) = 1 for x = sum e_i (x) n_i + y (x) n."""
    cnt = 0
    for diag in itertools.product(range(trA + 1), repeat=k):
        if sum(diag) != trA: continue
        pairs = list(itertools.combinations(range(k), 2))
        rng = [range(-int(math.isqrt(diag[i] * diag[j])), int(math.isqrt(diag[i] * diag[j])) + 1) for i, j in pairs]
        for offs in itertools.product(*rng):
            A = np.diag(np.array(diag, float))
            for (i, j), v in zip(pairs, offs): A[i, j] = A[j, i] = v
            if np.linalg.eigvalsh(A)[0] < -1e-9: continue
            for c in itertools.product(*[range(-int(math.isqrt(dd)), int(math.isqrt(dd)) + 1) for dd in diag]):
                M = np.zeros((k + 1, k + 1)); M[:k, :k] = A; M[:k, k] = c; M[k, :k] = c; M[k, k] = 1
                if np.linalg.eigvalsh(M)[0] > -1e-9: cnt += 1
    return cnt
EVENSUB = False
def EVEN(x, n):
    """Lemma 6.2': the sum over zero-sum sub-multisets T of n non-principal prime factors of prod_{i in T} 1/N p_i is
    avg_chi prod_i (1 + x_i chi(g_i)) <= prod_i (avg_chi |1 + x_i chi(g_i)|^n)^{1/n} <= ((1+x)^n + (1-x)^n)/2 (Hoelder;
    chi(g_i) is uniform on mu_m, m >= 2, and c -> (1 + x^2 + 2xc)^{n/2} is convex, so the chord bound applies)."""
    return ((1 + x) ** n + (1 - x) ** n) / 2 if n >= 2 else mpf(1)
def hbar_k2(d, qmin, l, X):
    """Lemma 6.2 with every prime norm >= qmin (m(K) = 1, Corollary 8.3 for the primes above 2)."""
    seq = [q for q, p, f in Z.PP if q >= qmin for _ in range(d // f)]
    q1 = min(seq); x = 1 / mpf(q1); L0 = sorted(q for q in seq if Z.PF[q][0] != 2) + [2 ** d]
    def hc(Y):
        def P0(n0):
            out = mpf(1)
            for j in range(n0): out *= (1 + 1 / mpf(L0[j])) if L0[j] <= L0[0] ** 2 else (1 + x)
            return out
        kk = int(math.floor(float(log(mpf(Y)) / log(mpf(q1))) + 1e-12)) if Y >= q1 else 0
        best = P0(min(l - 1, kk))
        for n0 in range(0, min(l - 2, kk - 2) + 1):
            n1 = kk - n0; best = max(best, P0(n0) * (EVEN(x, n1) if EVENSUB else (1 + x) ** n1 - n1 * x))
        return best
    X = max(mpf(X), mpf(1)); best = hc(X) / sqrt(X); j = int(math.floor(float(log(X) / log(mpf(q1))))) + 1
    while True:
        Y = mpf(q1) ** j; best = max(best, hc(Y) / sqrt(Y))
        if ((1 + 1 / mpf(q1)) / sqrt(mpf(q1))) ** j < best: break
        j += 1
    return sqrt(X) * best
def excluded_e8(d, k, D, qmin, use4=True):
    X = lambda l: (mpf(l) / d) ** d * D
    up = lambda v: Fr(int(ceil(v * (1 + mpf(10) ** -30))))
    def fac(l, n):
        if LOGD1 is None or n == 0: return mpf(1)
        return min(mpf(1), mpf(amgm.factor(d, l, LOGD1, n)[0]) + mpf(10) ** -12)
    G2 = math.comb(k, 2); R = 240
    U = [Fr(k)]
    U.append(Fr(k * (1 + 2 ** d) + k * (k - 1) + R // 2) + (up(G2 * fac(2, G2) * X(2) * hbar_k2(d, qmin, 2, X(2))) if G2 else 0))
    N3 = Z.Ncount(1, k, 3) + 3 * k * (R // 2)
    U.append(up(N3 * fac(3, N3) * X(3) * hbar_k2(d, qmin, 3, X(3))))
    N4 = Z.Ncount(1, k, 4) + (R // 2) * joint_count(k, 2) + 2160 // 2 + R // 2 + math.comb(R // 2, 2)
    U4 = up(N4 * fac(4, N4) * X(4) * hbar_k2(d, qmin, 4, X(4)))
    Rw = Z.rows(d); s = (-1) ** d; r = len(Rw[0]); assert r == 3
    c = [s * Rw[0][j] * U[j] for j in range(3)]
    A, b = [], []
    for i in range(3):
        e = [Fr(0)] * 3; e[i] = Fr(1); A.append(e); b.append(Fr(1))
    for n in range(4, Z.LMAX + 1):
        A.append([-Rw[n][j] * U[j] for j in range(3)]); b.append(Fr(0))
    if use4: A.append([Rw[4][j] * U[j] for j in range(3)]); b.append(U4)
    v = Z.simplex_max(c, A, b)
    return mpf(v.numerator) / v.denominator < D ** mpf(1.5) / (4 * mpi ** 2) ** d
def threshold_e8(d, k, lowb, qmin):
    global LOGD1
    t0 = d * math.log(lowb); LOGD1 = None
    ex = lambda t: excluded_e8(d, k, mp.e ** t, qmin)
    def bis(lo, hi):
        for _ in range(50):
            mid = (lo + hi) / 2
            if ex(mid): hi = mid
            else: lo = mid
        return hi
    if ex(t0): return None
    hi = bis(t0, d * math.log(10 ** 4))
    while True:
        LOGD1 = hi
        if ex(t0): LOGD1 = None; return None
        new = bis(t0, hi)
        if new > hi - 1e-7 * d: LOGD1 = None; return math.exp(hi / d)
        hi = new
if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'e8':
    out = open('results/etype/zk_lattice_e8.txt', 'w')
    def p(t): print(t, flush=True); out.write(t + '\n')
    p("# Classical forms, principal codifferent, L = Z^4 + E8 in degree 12: T_2, T_3, T_4 bounds, prime norms >= 9 (A8 in E8).")
    print("joint count", joint_count(4, 2))
    lowb = 3 * math.exp(Z.logL(4, [], []))
    t = threshold_e8(12, 4, lowb, 9)
    p(f"d=12 L=Z^4+E8 lower bound {lowb:.3f} | classical: " + ("EXCLUDED" if t is None else f"upper {t:.3f}"))

def jc(k, trA, Gm):
    """#{(A, C)}: [[A, C], [C^t, Gm]] integral psd, A k x k with Tr A = trA (Gram data of the Z^k coefficients n_i
    against coefficients m_t of fixed Gram matrix Gm)."""
    s = len(Gm); cnt = 0; Gm = np.array(Gm, float)
    for diag in itertools.product(range(trA + 1), repeat=k):
        if sum(diag) != trA: continue
        pairs = list(itertools.combinations(range(k), 2))
        rng = [range(-int(math.isqrt(diag[i] * diag[j])), int(math.isqrt(diag[i] * diag[j])) + 1) for i, j in pairs]
        for offs in itertools.product(*rng):
            A = np.diag(np.array(diag, float))
            for (i, j), v in zip(pairs, offs): A[i, j] = A[j, i] = v
            if np.linalg.eigvalsh(A)[0] < -1e-9: continue
            crng = [range(-int(math.isqrt(int(diag[i] * Gm[t, t]))), int(math.isqrt(int(diag[i] * Gm[t, t]))) + 1)
                    for i in range(k) for t in range(s)]
            for cs in itertools.product(*crng):
                M = np.zeros((k + s, k + s)); M[:k, :k] = A; M[k:, k:] = Gm
                C = np.array(cs, float).reshape(k, s); M[:k, k:] = C; M[k:, :k] = C.T
                if np.linalg.eigvalsh(M)[0] > -1e-9: cnt += 1
    return cnt
def counts_e8(k):
    """Upper bounds for #T_l, l = 3, 4, 5, for L = Z^k + E8 and classical forms: the E8 part has norm 0, 2 (root (x) n)
    or 4 (y (x) n with |y|^2 = 4; root (x) n with Q(n) = 2; two roots (x) an orthonormal pair)."""
    R2, R4, P2 = 120, 1080, math.comb(120, 2)
    T = {}
    T[3] = Z.Ncount(1, k, 3) + R2 * jc(k, 1, [[1]])
    T[4] = Z.Ncount(1, k, 4) + R2 * jc(k, 2, [[1]]) + R4 + R2 + P2
    T[5] = Z.Ncount(1, k, 5) + R2 * jc(k, 3, [[1]]) + R4 * jc(k, 1, [[1]]) + R2 * jc(k, 1, [[2]]) + P2 * jc(k, 1, [[1, 0], [0, 1]])
    return T
def excluded_e8b(d, k, D, qmin, T):
    X = lambda l: (mpf(l) / d) ** d * D
    up = lambda v: Fr(int(ceil(v * (1 + mpf(10) ** -30))))
    def fac(l, n):
        if LOGD1 is None or n == 0: return mpf(1)
        return min(mpf(1), mpf(amgm.factor(d, l, LOGD1, n)[0]) + mpf(10) ** -12)
    G2 = math.comb(k, 2); R = 240
    U = [Fr(k), Fr(k * (1 + 2 ** d) + k * (k - 1) + R // 2) + (up(G2 * fac(2, G2) * X(2) * hbar_k2(d, qmin, 2, X(2))) if G2 else 0)]
    U.append(up(T[3] * fac(3, T[3]) * X(3) * hbar_k2(d, qmin, 3, X(3))))
    Ux = {n: up(T[n] * fac(n, T[n]) * X(n) * hbar_k2(d, qmin, n, X(n))) for n in (4, 5)}
    Rw = Z.rows(d); s = (-1) ** d
    c = [s * Rw[0][j] * U[j] for j in range(3)]
    A, b = [], []
    for i in range(3):
        e = [Fr(0)] * 3; e[i] = Fr(1); A.append(e); b.append(Fr(1))
    for n in range(4, Z.LMAX + 1):
        A.append([-Rw[n][j] * U[j] for j in range(3)]); b.append(Fr(0))
        if n in Ux: A.append([Rw[n][j] * U[j] for j in range(3)]); b.append(Ux[n])
    v = Z.simplex_max(c, A, b)
    return mpf(v.numerator) / v.denominator < D ** mpf(1.5) / (4 * mpi ** 2) ** d
if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'e8b':
    EVENSUB = len(sys.argv) > 2 and sys.argv[2] == 'even'
    k, d = 4, 12; T = counts_e8(k); print("counts", T, flush=True)
    lowb = 3 * math.exp(Z.logL(4, [], [])); t0 = d * math.log(lowb)
    ex = lambda t: excluded_e8b(d, k, mp.e ** t, 9, T)
    LOGD1 = None; r0 = ex(t0); print("without Lemma 6.3:", r0, flush=True)
    hi = d * math.log(15.276)
    while True:
        LOGD1 = hi
        if ex(t0): print("EXCLUDED with Lemma 6.3 for |Delta|^{1/12} <=", math.exp(hi / d)); break
        lo_, hi_ = t0, hi
        for _ in range(40):
            mid = (lo_ + hi_) / 2
            if ex(mid): hi_ = mid
            else: lo_ = mid
        print("bound", math.exp(hi_ / d), flush=True)
        if hi_ > hi - 1e-7 * d: break
        hi = hi_
if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'e8c':
    # Z^4 + E8, d = 12, classical: lower bound (12/8)/g8 from the E8 roots (src/e8_roots.py), then the window chain.
    EVENSUB = True
    k, d = 4, 12; T = counts_e8(k); G8 = 0.09486297850921312; low = 1.5 / G8; t0 = d * math.log(low)
    ex = lambda t: excluded_e8b(d, k, mp.e ** t, 9, T)
    out = open('results/etype/zk_lattice_e8.txt', 'w')
    def p(t): print(t, flush=True); out.write(t + '\n')
    p("# Classical forms, principal codifferent, L = Z^4 + E8 (d = 12), src/zk_lattice.py e8c.  Counts of T_3, T_4, T_5 by the")
    p("# configurations of the E8 part: " + str(T) + "; prime norms >= 9 (A8 in E8); Lemma 6.2 with the character bound.")
    p(f"# Lower bound: max((12/4) rho_4, (12/8)/g8) with g8 <= {G8} (results/etype/e8_roots.txt): {low:.4f}")
    LOGD1 = None
    lo, hi = t0, d * math.log(100.0)
    assert ex(hi)
    for _ in range(50):
        mid = (lo + hi) / 2
        if ex(mid): hi = mid
        else: lo = mid
    p(f"without Lemma 6.3 the programme fails for |Delta|^(1/12) >= {math.exp(hi / d):.4f}")
    LOGD1 = hi
    r = ex(t0)
    p(f"with Lemma 6.3 for |Delta|^(1/12) <= {math.exp(hi / d):.4f}: fails at the lower bound {low:.4f}: {r}")
    p("EXCLUDED" if r else "not excluded")
