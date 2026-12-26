# A classification-free exclusion of classical universal forms for principal codifferent (roadmap, Lemmas 6.19, 6.20 and
# Theorem 6.21).  Only the theta series of L = Z^k + L_0 enters, never a list of lattices, and there is no cover over
# the prime ideals of small norm.
#  * Trade-off (Lemma 6.19).  Fix c and Q.  A prime ideal of norm q < Q adds g_q(c) to the lower bound of Lemma 6.16 for
#    log|Delta| and multiplies the bounds for the divisor sums in Siegel's identity for the class [O_K] by at most
#    q/(q-1).  With rho = min g_q(c) / (2 log(q/(q-1))) over the allowed q < Q, eps = log(Q/(Q-1))/log Q and
#    rho (1 - 2 eps) >= 1, a field exists only if  V(B^d) (4 pi^2)^d / B^(3d/2) * Q/(Q-1) * (B/P_0)^(d/(2 rho)) >= 1,
#    where V(D) is the linear programme of Siegel's identity with the divisor factor kappa_Q(X) =
#    (Q/(Q-1))^floor(log X / log Q) for the prime ideals of norm >= Q alone, P_0 is Lemma 6.16 without prime ideals,
#    and B >= P_0 is a lower bound for |Delta|^(1/d) that holds for every set of small prime ideals.
#  * Admissible theta series (before Theorem 6.21): a_0 = 1, a_1 = -2n, N_b >= 0 even, shadow coefficients >= 0 integral
#    (theta_S = sum_j a_j (-1/16)^j theta_2^(n-8j) (theta_3 theta_4)^(4j)), and N_2 at most the number of roots of a root
#    system of rank <= n whose components D_r satisfy Lemma 6.20 (n - r = 8 with r even, or >= 12); D_n^+
#    (n = 0 mod 4) separately.
#  * The counts N_b are affine in the free coefficients, and V is nondecreasing in them, so a family is cut into
#    segments in N_2 (strips) and the criterion is checked at the componentwise maximum (and the lower bound at the
#    minimum) of the counts over each strip.
# Run from higher-degree/:
#   python3 src/uniform.py constants          -> Q, c, P_0, rho, eps for 8 <= d <= 31
#   python3 src/uniform.py sweep 10,...,31 4   -> results/etype/general/uniform_sweep.txt (4 processes)
#   python3 src/uniform.py threshold 30,31     -> the least N_2 not excluded for k = 0, min L = 2
import sys, math
sys.path.insert(0, 'src')
import zd_principal as Z, zk_general as G, rank18 as R18, large_min as LM, poitou as P
from fractions import Fraction as Fr
from mpmath import mp, mpf, ceil, pi as mpi
from multiprocessing import Pool
G.LMAXT = 6
LMX = 6
def prime_powers(Q):
    out = []
    for p in range(2, Q):
        if all(p % r for r in range(2, int(p ** 0.5) + 1)):
            q = p
            while q < Q: out.append(q); q *= p
    return sorted(out)
_cc = {}
def constants(d, Q, k=0):
    """c (maximising the bound of Lemma 6.16 with no prime ideals), P_0, rho over the prime powers q < Q allowed when
    L = Z^k + L_0 (q >= 2k + 1 if q is odd, q >= k + 1 if q is even), and eps"""
    if d not in _cc:
        cs = [mpf(x) / 8 for x in range(8, 160)]
        _cc[d] = max(cs, key=lambda c: P.logdisc_lower(d, {}, c))
    c = _cc[d]
    P0 = math.exp(float(P.logdisc_lower(d, {}, c)) / d)
    qs = [q for q in prime_powers(Q) if q >= (k + 1 if q % 2 == 0 else 2 * k + 1)]
    rho = min([float(P.pgain(q, c)) / (2 * math.log(q / (q - 1))) for q in qs] + [1e9])
    eps = math.log(Q / (Q - 1)) / math.log(Q)
    return float(c), P0, rho, eps
def kappa_fn(Q):
    lq = math.log(Q); f = mpf(Q) / (Q - 1)
    return lambda X: f ** int(math.floor(float(mp.log(X)) / lq + 1e-12)) if X >= 1 else mpf(1)
def up(v): return Fr(int(ceil(v * (1 + mpf(10) ** -30))))
def lp(U, Ux, d, keep):
    Rw = Z.rows(d); s = (-1) ** d; r = len(Rw[0])
    c = [s * Rw[0][j] * U[j] for j in keep]; A, b = [], []
    for i in range(len(keep)):
        e = [Fr(0)] * len(keep); e[i] = Fr(1); A.append(e); b.append(Fr(1))
    for n in range(r + 1, Z.LMAX + 1):
        A.append([-Rw[n][j] * U[j] for j in keep]); b.append(Fr(0))
        if n in Ux: A.append([Rw[n][j] * U[j] for j in keep]); b.append(Ux[n])
    v = Z.simplex_max(c, A, b)
    return mpf(v.numerator) / v.denominator
def V_k(d, k, N, D, kap):
    """k >= 1 (m(K) = 1): the LP of src/zk_general.py excl with divisor factor kap; N = counts of L_0."""
    X = lambda l: (mpf(l) / d) ** d * D
    r = len(Z.rows(d)[0]); G2 = math.comb(k, 2); R = N[2]
    T = {l: G.Tcount(k, N, l) for l in range(3, LMX + 1)}
    U = [Fr(k), Fr(k * (1 + 2 ** d) + k * (k - 1) + R // 2) + (up(G2 * X(2) * kap(X(2))) if G2 else 0)]
    for l in range(3, r + 1): U.append(up(T[l] * X(l) * kap(X(l))))
    Ux = {n: up(T[n] * X(n) * kap(X(n))) for n in T if n > r}
    return lp(U, Ux, d, list(range(r)))
def V_m(d, m, N, D, kap):
    """k = 0, L = L_0 of minimum m >= 2: the LP of src/rank18.py excl18 with divisor factor kap."""
    X = lambda l: (mpf(l) / d) ** d * D
    r = len(Z.rows(d)[0]); assert r <= LMX
    T = {l: R18.mcount(N, l, m) for l in range(m + 2, LMX + 1)}
    def layer(l):
        if l < m: return Fr(0)
        if l <= m + 1: return Fr(N[l] // 2)
        return up(T[l] * X(l) * kap(X(l)))
    U = [layer(j + 1) for j in range(r)]
    Ux = {n: layer(n) for n in range(r + 1, LMX + 1)}
    return lp(U, Ux, d, [j for j in range(r) if j + 1 >= m])
def criterion(d, k, m, Nmax, B, consts, Q):
    """the left side of the criterion at D = B^d, B >= P_0 (< 1 means excluded)"""
    c, P0, rho, eps = consts
    assert rho * (1 - 2 * eps) >= 1
    B = max(B, P0); D = mpf(B) ** d; kap = kappa_fn(Q)
    v = V_k(d, k, Nmax, D, kap) if k >= 1 else V_m(d, m, Nmax, D, kap)
    return float(v * (4 * mpi ** 2) ** d / D ** mpf(1.5) * Q / (Q - 1) * (mpf(B) / P0) ** (d / (2 * rho)))
def lower(d, k, m, Nmin):
    """lower bounds for |Delta|^(1/d) valid for every set of small prime ideals: N(delta_0) <= (m/d)^d, and Lemma 6.3
    for the squares of units in T_1, T_2 (k >= 1: k + k(k-1) + N_2/2 of them) or T_m, T_{m+1} (k = 0)"""
    if k >= 1: return max(float(d), LM.lower_pts(k, 1, d), LM.lower_pts(k * (k - 1) + Nmin[2] // 2, 2, d))
    return max(d / m, LM.lower_pts(Nmin[m] // 2, m, d), LM.lower_pts(Nmin[m + 1] // 2, m + 1, d))
    b = [d / m]
    if m == 2: b.append(LM.lower_pts(N2min // 2, 2, d))
    if m == 3: b.append(LM.lower_pts(N3min // 2, 3, d))
    return max(b)
# ---- admissible theta series of unimodular lattices L_0 of rank n without vectors of norm 1 ----
def _mul(a, b, P):
    out = [Fr(0)] * P
    for i, x in enumerate(a):
        if x:
            for j in range(P - i): out[i + j] += x * b[j]
    return out
def _pow(a, e, P):
    out = [Fr(1)] + [Fr(0)] * (P - 1)
    for _ in range(e): out = _mul(out, a, P)
    return out
def shadow_basis(n, S):
    """theta_S = sum_j a_j (-1)^j 16^-j theta_2^(n-8j) (theta_3 theta_4)^(4j) (Conway-Sloane, Chapter 7), in powers
    q^(n/4 - 2J + i), i < S, J = n // 8, with theta_2 = 2 q^(1/4) psi, psi = sum_{m>=0} q^(m(m+1))."""
    J = n // 8; P = S + 2 * J
    psi = [Fr(0)] * P; t4 = [Fr(0)] * P; t3 = [Fr(0)] * P
    for m in range(P):
        if m * (m + 1) < P: psi[m * (m + 1)] += 1
    for m in range(-P, P + 1):
        if m * m < P: t4[m * m] += (-1) ** (m % 2); t3[m * m] += 1
    t34 = _mul(t3, t4, P)
    out = []
    for j in range(J + 1):
        v = _mul(_pow(psi, n - 8 * j, P), _pow(t34, 4 * j, P), P)
        sh = 2 * (J - j); c = Fr((-1) ** j) * Fr(2) ** (n - 12 * j)
        out.append([c * v[i - sh] if i >= sh else Fr(0) for i in range(S)])
    return out
_TL = {}
def theta_lin(n, top=LMX, S=6):
    if (n, top, S) not in _TL: _TL[(n, top, S)] = _theta_lin(n, top, S)
    return _TL[(n, top, S)]
def _theta_lin(n, top, S):
    """N_b and shadow coefficients s_i as affine functions of the free coefficients a_2, ..., a_J
    (a_0 = 1, a_1 = -2n since N_1 = 0): lists of (constant, [coefficients])."""
    B = LM.theta_basis(n, top + 1); C = shadow_basis(n, S); J = n // 8
    fix = [1, -2 * n]
    N = [(Fr(sum(fix[j] * B[j][b] for j in range(min(2, J + 1)))), [Fr(B[j][b]) for j in range(2, J + 1)]) for b in range(top + 1)]
    s = [(sum(fix[j] * C[j][i] for j in range(min(2, J + 1))), [C[j][i] for j in range(2, J + 1)]) for i in range(S)]
    return N, s
def ev(f, a): return f[0] + sum(x * y for x, y in zip(f[1], a))
def dallowed(n, r):
    """Lemma 6.20: a component D_r, r >= 5, of the root system of L_0 (rank n, minimum >= 2) has n - r = 0 (and then
    L_0 = D_n^+, treated separately), n - r = 8 with r even, or n - r >= 12"""
    s = n - r
    return r == 4 or s >= 12 or (s == 8 and r % 2 == 0)
def rmax(n):
    """the largest number of roots of a root system of rank <= n with simply laced components whose components D_r
    satisfy Lemma 6.20 (D_n^+ is treated separately)"""
    comp = {}
    for r in range(1, n + 1):
        v = [r * (r + 1)]
        if r >= 4 and dallowed(n, r): v.append(2 * r * (r - 1))
        v.append({6: 72, 7: 126, 8: 240}.get(r, 0))
        comp[r] = max(v)
    best = [0] * (n + 1)
    for t in range(1, n + 1): best[t] = max([best[t - 1]] + [best[t - r] + comp[r] for r in range(1, t + 1)])
    return best[n]
def admissible(n):
    """the admissible theta series: dict t -> sorted list of a = [a_2, ..., a_J] (t = s_0 for J = 3, else 0) with
    0 <= N_2 <= rmax(n), N_b >= 0 even for 2 <= b <= 6, and shadow coefficients s_i >= 0 integral for i < 6"""
    N, s = theta_lin(n); J = n // 8
    if J < 2:
        ok0 = all(ev(f, []) >= 0 and ev(f, []).denominator == 1 and ev(f, []).numerator % 2 == 0 for f in N[2:]) and \
              all(ev(f, []) >= 0 and ev(f, []).denominator == 1 for f in s)
        return {0: [[]]} if ok0 else {}
    assert J <= 3
    lo0 = -N[2][0]; hi0 = rmax(n) - N[2][0]           # a_2 = N_2 - N[2][0]
    def solve(a3):
        """the a_2 in [lo0, hi0] satisfying every constraint, for fixed a_3: each form is alpha + beta a_2"""
        lo, hi = Fr(lo0), Fr(hi0); forms = []
        for f, even in [(g, True) for g in N[2:]] + [(g, False) for g in s]:
            alpha = f[0] + (f[1][1] * a3 if J == 3 else 0); beta = f[1][0]
            if beta > 0: lo = max(lo, -alpha / beta)
            elif beta < 0: hi = min(hi, -alpha / beta)
            elif alpha < 0: return []
            forms.append((alpha, beta, 2 if even else 1))
        out = []
        for a2 in range(math.ceil(lo), math.floor(hi) + 1):
            if all(((alpha + beta * a2) / m).denominator == 1 for alpha, beta, m in forms): out.append([a2] if J == 2 else [a2, a3])
        return out
    if J == 2: v = solve(0); return {0: v} if v else {}
    out = {}; step = Fr(2) ** (36 - n); t = 0
    while True:
        a3 = -step * t
        if all(ev(N[3], [a2, a3]) < 0 for a2 in (lo0, hi0)): break
        v = solve(a3)
        if v: out[t] = v
        t += 1
    return out
def dnplus(n, top=LMX):
    """N_b(D_n^+) for b <= top, n = 0 (mod 4): (theta_3^n + theta_4^n + theta_2^n)/2"""
    P = top + 1; t3 = [Fr(0)] * P; t4 = [Fr(0)] * P; psi = [Fr(0)] * P
    for m in range(-P, P + 1):
        if m * m < P: t3[m * m] += 1; t4[m * m] += (-1) ** (m % 2)
    for m in range(P):
        if m * (m + 1) < P: psi[m * (m + 1)] += 1
    a, b, c = _pow(t3, n, P), _pow(t4, n, P), _pow(psi, n, P)
    return [int((a[i] + b[i] + (Fr(2) ** n * c[i - n // 4] if i >= n // 4 else 0)) / 2) for i in range(P)]
QS = (256, 128, 64, 32, 16)
_C = {}
def best_constants(d, k=0):
    if (d, k) not in _C:
        for Q in QS:
            cs = constants(d, Q, k)
            if cs[2] * (1 - 2 * cs[3]) >= 1: _C[(d, k)] = (Q, cs); break
        else: _C[(d, k)] = None
    return _C[(d, k)]
def counts_at(n, a, top=LMX):
    if n == 0: return [1] + [0] * top
    if a == 'D+': return dnplus(n, top)
    N, s = theta_lin(n, top)
    return [int(ev(f, a)) for f in N]
def strip_max(n, pts):
    """componentwise maximum and minimum of N_b over the segment between the first and last points (N_b affine)"""
    A, B = counts_at(n, pts[0]), counts_at(n, pts[-1])
    return [max(x, y) for x, y in zip(A, B)], [min(x, y) for x, y in zip(A, B)]
def cases(d):
    """(k, m, n, t, list of points) to be excluded in degree d"""
    out = [(d, 1, 0, 0, [[]])]
    for k in range(0, d):
        n = d - k
        if n < 8: continue
        A = admissible(n)
        if n % 4 == 0 and n >= 12: A['D+'] = ['D+']
        for t, v in A.items():
            if k >= 1: out.append((k, 1, n, t, v))
            else:
                z = [a for a in v if counts_at(n, a)[2] == 0]; p = [a for a in v if counts_at(n, a)[2] > 0]
                for a in z: out.append((0, 3 if counts_at(n, a)[3] > 0 else 4, n, t, [a]))
                if p: out.append((0, 2, n, t, p))
    return out
def exclude(d, k, m, n, pts):
    """bisect the strip until the criterion holds on every piece; returns (pieces, worst value) or None"""
    Q, cs = best_constants(d, k)
    todo = [pts]; pieces = 0; worst = 0.0
    while todo:
        P_ = todo.pop()
        Nmax, Nmin = strip_max(n, P_)
        val = criterion(d, k, m, Nmax, lower(d, k, m, Nmin), cs, Q)
        if val < 1: pieces += 1; worst = max(worst, val); continue
        if len(P_) == 1: return None, val
        h = len(P_) // 2; todo += [P_[:h], P_[h:]]
    return pieces, worst
def job(a):
    d, (k, m, n, t, pts) = a
    r = exclude(d, k, m, n, pts)
    return d, k, m, n, t, len(pts), r
if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'constants':
        for d in range(8, 32):
            bc = best_constants(d)
            print(f"d={d}: " + (f"Q={bc[0]} c={bc[1][0]:.3f} P_0={bc[1][1]:.4f} rho={bc[1][2]:.4f} eps={bc[1][3]:.5f}" if bc else "no Q"), flush=True)
    if mode == 'sweep':
        ds = [int(x) for x in sys.argv[2].split(',')]
        jobs = [(d, c) for d in ds for c in cases(d)]
        with Pool(int(sys.argv[3]) if len(sys.argv) > 3 else 4) as Pl:
            for d, k, m, n, t, npts, (pieces, worst) in Pl.imap_unordered(job, jobs):
                print(f"d={d} k={k} m={m} rank L_0={n} s_0={t} theta series={npts}: " +
                      (f"excluded in {pieces} strips, criterion <= {worst:.4f}" if pieces else f"FAILS ({worst:.4f})"), flush=True)
def threshold(a):
    """k = 0, m = 2: the longest initial segment (in N_2) of the family excluded by one strip; returns the least N_2
    outside it (None if the whole family is excluded)"""
    d, n, t, pts = a
    Q, cs = best_constants(d, 0)
    def ok(i):
        Nmax, Nmin = strip_max(n, pts[:i + 1])
        return criterion(d, 0, 2, Nmax, lower(d, 0, 2, Nmin), cs, Q) < 1
    if ok(len(pts) - 1): return d, t, None
    lo, hi = -1, len(pts) - 1                            # ok(lo) (lo = -1: empty), not ok(hi)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ok(mid): lo = mid
        else: hi = mid
    return d, t, counts_at(n, pts[hi])[2]
if __name__ == '__main__' and sys.argv[1] == 'threshold':
    ds = [int(x) for x in sys.argv[2].split(',')]
    jobs = []
    for d in ds:
        for t, v in admissible(d).items():
            p = [a for a in v if counts_at(d, a)[2] > 0]
            if p: jobs.append((d, d, t, p))
    res = {}
    with Pool(4) as Pl:
        for d, t, N2 in Pl.imap_unordered(threshold, jobs):
            if N2 is not None: res.setdefault(d, []).append(N2)
    for d in ds:
        print(f"d={d}, k=0, min L = 2: every admissible theta series with N_2 < {min(res[d]) if d in res else 'inf'} is excluded; "
              f"{len(res.get(d, []))} families are not excluded in full", flush=True)
