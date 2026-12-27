# Principal codifferent, twisted trace lattice L = Z^d: upper bounds for |Delta_K|^{1/d} from Siegel's formula,
# the pair lower bound with congruences, and the box covering over the numbers of small prime ideals.
# Run from higher-degree/:
#   python3 src/zd_principal.py table            -> results/etype/zd_bounds.txt
#   python3 src/zd_principal.py cover DEGREES MODES QS   (e.g. cover 17,18 1 2,3,4,5,7)
#   python3 src/zd_principal.py large [class]    -> results/etype/zd_largeprimes[_class].txt
#   python3 src/zd_principal.py amgm [DEGREES]   -> results/etype/zd_amgm.txt (class identity, Lemmas 4.2(4), 6.2, 6.3)
# Notation and proofs: notes/roadmap-d43.tex, Sections 2, 5 and 6.  Everything is exact or rounded in the safe direction:
# the LP is solved in rational arithmetic and its value is certified by an explicit dual solution.
import sys, math
from fractions import Fraction as Fr
from math import comb
import numpy as np
import os
import amgm
import classes as mod2cls
import profile63
from scipy.special import roots_genlaguerre
from mpmath import mp, mpf, log, sqrt, ceil, pi as mpi
mp.dps = 60
ROWS = 'results/etype/siegel_rows/exrel_{}.txt'     # a_n = sum_j c_nj a_j on M_{2d}, n = 0 and n > r_d (src/siegel_rows.gp)
COUNTS = 'results/etype/psd_counts.txt'              # c_k(l): mode 1 classical, mode 2 half-integral (src/psdcount*.c)
LMAX = 48

counts = {}
for line in open(COUNTS):
    mode, l, k, c = map(int, line.split()); counts[(mode, l, k)] = c
def Ncount(mode, d, l):                                  # #S_l(Z^d) = sum_k binom(d,k) c_k(l), or None if not computed
    if all((mode, l, k) in counts for k in range(1, min(l, d) + 1)):
        return sum(comb(d, k) * counts[(mode, l, k)] for k in range(1, min(l, d) + 1))
    return None
_rows = {}
def rows(d):
    if d not in _rows:
        R = {}
        for line in open(ROWS.format(d)):
            p = line.split(); R[int(p[0])] = [Fr(x) for x in p[1:]]
        _rows[d] = R
    return _rows[d]

# ---------- divisor factor ----------
def primepowers(N):
    out = []
    for p in range(2, N):
        if all(p % q for q in range(2, int(p ** 0.5) + 1)):
            q, f = p, 1
            while q < N: out.append((q, p, f)); q *= p; f += 1
    return sorted(out)
PP = primepowers(6000)
PF = {q: (p, f) for q, p, f in PP}
def seq_box(d, QS, lo, hi):
    """Sorted list of prime-ideal norms (with multiplicity) containing the norms of the prime ideals of every field of
    degree d whose number of prime ideals of norm q lies in [lo_q, hi_q] for q in QS."""
    used = {}
    for i, q in enumerate(QS):
        p, f = PF[q]; used[p] = used.get(p, 0) + f * lo[i]
    seq = []
    for q, p, f in PP:
        m = hi[QS.index(q)] if q in QS else (d - used.get(p, 0)) // f
        seq += [q] * max(m, 0)
    return seq
def Hbar(seq, X):
    """X^{1/2} sup_{Y >= X} Ht(Y) Y^{-1/2}, where Ht(Y) = max prod (1 + 1/q) over sub-multisets of seq with product <= Y
    (the greedy initial segment).  Hbar >= Ht and Hbar(X)/X^{1/2} is nonincreasing."""
    X = max(mpf(X), mpf(1))
    lX = log(X); s = mpf(0); P = mpf(1); k = 0
    while k < len(seq) and s + log(seq[k]) <= lX: s += log(seq[k]); P *= 1 + mpf(1) / seq[k]; k += 1
    best = P / sqrt(X); Pj, sj = P, s
    for j in range(k, len(seq)):                       # values at the later jump points Y = q_1...q_j
        Pj *= 1 + mpf(1) / seq[j]; sj += log(seq[j]); v = Pj / mp.e ** (sj / 2); best = max(best, v)
        if seq[j] > 2 and v < best * mpf(10) ** -6: break   # (1+1/q)/sqrt(q) < 1 for q >= 3: decreasing from here
    return sqrt(X) * best

# ---------- exact LP with dual certificate ----------
def simplex_max(c, A, b):
    """max c.x s.t. A x <= b, x >= 0, with b >= 0; exact, Bland's rule.  Returns b.y for a verified dual solution y."""
    m, n = len(A), len(c)
    T = [row[:] + [b[i]] for i, row in enumerate(A)]
    obj = [-ci for ci in c] + [Fr(0)]
    basis = [n + i for i in range(m)]; nonb = list(range(n))
    while True:
        cand = [(nonb[j], j) for j in range(n) if obj[j] < 0]
        if not cand: break
        _, jj = min(cand); best = None
        for i in range(m):
            if T[i][jj] > 0:
                key = (T[i][n] / T[i][jj], basis[i])
                if best is None or key < best[0]: best = (key, i)
        if best is None: raise ValueError('unbounded LP')
        ii = best[1]; piv = T[ii][jj]
        rowp = [x / piv for x in T[ii]]; rowp[jj] = 1 / piv
        for i in range(m):
            if i != ii and T[i][jj] != 0:
                f = T[i][jj]; Ti = T[i]
                for k in range(n + 1): Ti[k] -= f * rowp[k]
                Ti[jj] = -f / piv
        f = obj[jj]
        for k in range(n + 1): obj[k] -= f * rowp[k]
        obj[jj] = -f / piv
        T[ii] = rowp; basis[ii], nonb[jj] = nonb[jj], basis[ii]
    y = [Fr(0)] * m
    for j in range(n):
        if nonb[j] >= n: y[nonb[j] - n] = obj[j]
    assert all(v >= 0 for v in y)
    for j in range(n): assert sum(A[i][j] * y[i] for i in range(m)) >= c[j]
    return sum(b[i] * y[i] for i in range(m))
def U(mode, d, l, D, seq):          # upper bound for a_l / zeta_K(2), l >= 2: #S_l * X * Hbar(X), X = (l/d)^d D
    N = Ncount(mode, d, l)
    if N is None: return None
    X = (mpf(l) / d) ** d * D
    if X < 1: return Fr(0)
    exact = Fr(0)
    if EXACT_T2 and CLASS and l == 2:
        # Lemma 6.4: in S_2(Z^d) the d matrices 2E_ii give delta_0 2 w_i^2 with a_[O] = 1 + 2^d (2 is irreducible),
        # and the d(d-1) matrices with off-diagonal entry +-1 give delta_0 (w_i +- w_j)^2, squares of units, a_[O] = 1.
        exact = Fr(d * (1 + 2 ** d) + d * (d - 1)); N = N - d - d * (d - 1)
    H = (hclass2_bar(d, l, X) if HCLASS2 else hclass_bar(d, l, X)) if CLASS else Hbar(seq, X)     # Hbar bounds sigma/(N zeta_K(2)): not usable here
    if AMGM_LOGD is not None:                               # Lemma 6.3: valid for every field with log|Delta| <= AMGM_LOGD
        f = amgm.factor(d, l, AMGM_LOGD, N)[0]
        if CLASSES2 and mode == 2 and l >= 3 and os.path.exists(mod2cls.CLSDIR.format(l)):
            key = (d, l, round(AMGM_LOGD, 9), int(N))           # Lemma 6.3 within residue classes mod 2 (src/classes.py)
            if key not in _CLSF: _CLSF[key] = mod2cls.factor(d, l, AMGM_LOGD, int(N))
            f = min(f, _CLSF[key])
        if PROFILE and mode == 2 and l >= 3:
            G = 2 ** (d - 1)                                    # Tr(2 O^vee) = 2Z: T_l meets only the 2^(d-1) cosets
            m = -(-int(N) // G)                                 # of 2 O^vee in O^vee whose trace is = l mod 2
            if m <= PROFILE_MMAX:
                key = ('prof', d, l, round(AMGM_LOGD, 9), int(N), CASE_Q, CASE_SLO)
                if key not in _CLSF:
                    lg = AMGM_LOGD - d * math.log(2)
                    tot, y = profile63.coset_total(int(N), G, d, l, lg, 4 * m, case_gain(d), want_y=True)
                    tops = {}
                    for th in THETAS_SPLIT:                 # fewer than kstar elements of a coset have t >= th, and by
                        kc = amgm.kstar(d, l, lg, th)      # Karamata their sum is at most sum_{a < kc} e^{y_a}
                        if kc is not None: tops[th] = G * sum(math.exp(v) for v in y[:kc - 1]) * (1 + 1e-9) / int(N)
                    _CLSF[key] = (tot / int(N), tops)
                ftot, tops = _CLSF[key]
                if ftot < f:
                    f = ftot
                    if THSPLIT and CLASS and HCLASS2:       # weight t X h(tX) <= t X hbar(theta X) when t < theta
                        Hx = hclass2_bar(d, l, X); best = Hx * f
                        for th, ft in tops.items():
                            a = min(ft, f); best = min(best, Hx * a + hclass2_bar(d, l, th * X) * (f - a))
                        f = float(best / Hx)
        if f < 1: N = Fr(N) * Fr(f + 1e-12).limit_denominator(10 ** 15) + Fr(1, 10 ** 15)
    return exact + Fr(int(ceil(mpf(N.numerator if isinstance(N, Fr) else N) / (N.denominator if isinstance(N, Fr) else 1)
                       * X * H * (1 + mpf(10) ** -40))))
def hclass(d, l, Y):
    """Upper bound for sum_{c | (beta), c principal} 1/N c over totally positive beta with Tr(delta_0 beta) = l and
    N(beta) <= Y (roadmap, Lemma 6.2).  Every prime ideal has norm >= q1 (Lemma 4.2(4)).  With n0 principal and n1
    non-principal prime factors, counted with multiplicity: n0 + n1 <= log Y / log q1; n1 = 0 or n1 >= 2; and
    n0 <= l - 1, resp. l - 2 if n1 >= 2, since beta is a product of at most l - 1 non-units (Lemma 8.2).  The
    principal primes are not above 2 unless 2 is prime (Corollary 8.3), so their distinct norms dominate the list L0
    of norms not of the form 2^f, f < d; each repeated factor costs at most 1 + 1/q^2 <= 1 + 1/L0[n0-1] (checked).
    The sum is at most prod_{j<n0} (1 + 1/L0[j]) * ((1+1/q1)^n1 - n1/q1)."""
    q1 = min(seq_large(d)); x = 1 / mpf(q1)
    L0 = sorted(q for q in seq_large(d) if PF[q][0] != 2) + [2 ** d]
    def P0(n0):
        assert n0 == 0 or L0[n0 - 1] <= L0[0] ** 2
        out = mpf(1)
        for j in range(n0): out *= 1 + 1 / mpf(L0[j])
        return out
    k = int(math.floor(float(log(mpf(Y)) / log(mpf(q1))) + 1e-12)) if Y >= q1 else 0
    best = P0(min(l - 1, k))
    for n0 in range(0, min(l - 2, k - 2) + 1):
        n1 = k - n0; best = max(best, P0(n0) * ((1 + x) ** n1 - n1 * x))
    return best
def hclass_bar(d, l, X):
    """X^{1/2} sup_{Y >= X} hclass(Y) Y^{-1/2}: hclass jumps only at Y = q1^k, so the sup is over X and those points."""
    q1 = min(seq_large(d)); X = max(mpf(X), mpf(1)); best = hclass(d, l, X) / sqrt(X)
    k = int(math.floor(float(log(X) / log(mpf(q1))))) + 1
    while True:
        Y = mpf(q1) ** k; v = hclass(d, l, Y) / sqrt(Y)
        if v > best: best = v
        if ((1 + 1 / mpf(q1)) / sqrt(mpf(q1))) ** k < best: break   # hclass(q1^j) <= (1+1/q1)^j: no later j wins
        k += 1
    return sqrt(X) * best
EXACT_T2 = False   # Lemma 6.4: exact divisor terms for the known elements of T_2 (class mode)
AMGM_LOGD = None   # log of an upper bound for |Delta|: use the near-maximal-norm count of src/amgm.py (Lemma 6.3)
CLASSES2 = os.environ.get('CLASSES2') == '1'   # mode 2: also use mod-2 residue classes in Lemma 6.3 (src/classes.py)
_CLSF = {}
PROFILE = os.environ.get('PROFILE') == '1'   # Lemma 6.3 as a log-sum bound on each coset (src/profile63.py)
PROFILE_MMAX = 3000
THETAS_SPLIT = (0.7, 0.5, 0.4, 0.3)
CASE_Q, CASE_SLO, CASE_SHI = None, 0, None   # case: the number s of prime ideals of norm < CASE_Q is in [CASE_SLO, CASE_SHI]
THSPLIT = os.environ.get('THSPLIT') == '1'   # split the top layer at t = theta: divisor factor hbar(theta X) below
def prime_list(d):
    """seq_large(d), restricted in the current case: if at most CASE_SHI prime ideals have norm < CASE_Q, the i-th
    smallest norm of a prime ideal is at least the i-th entry of (the CASE_SHI smallest entries below CASE_Q) followed
    by the entries >= CASE_Q."""
    Q = sorted(seq_large(d))
    if CASE_Q is None or CASE_SHI is None: return Q
    return sorted([q for q in Q if q < CASE_Q][:CASE_SHI] + [q for q in Q if q >= CASE_Q])
def case_gain(d):
    """Lower bound for log N(0! 1! ... (K-1)!) of O when at least CASE_SLO prime ideals have norm < CASE_Q: the sum of
    the CASE_SLO smallest values of log q W(q, K) over the entries q < CASE_Q of seq_large(d)."""
    if CASE_Q is None or CASE_SLO == 0: return None
    small = [q for q in sorted(seq_large(d)) if q < CASE_Q]
    return lambda K: sum(sorted(math.log(q) * profile63.W(q, K) for q in small)[:CASE_SLO]) * (1 - 1e-12)
HCLASS2 = os.environ.get('HCLASS2') == '1'   # class divisor factor with the actual list of prime norms (hclass2_bar)
CLASS = False      # True: Siegel's identity for the class [O_K] (etype-zeta, Prop. 2.1) with the factor hclass_bar
def value(mode, d, D, seq, use_lp):
    """Upper bound for (-1)^d a_0 / zeta_K(2) = |Delta|^{3/2}/(4 pi^2)^d over all admissible coefficient vectors."""
    R = rows(d); r = len(R[0]); s = (-1) ** d
    Us = [Fr(d)]                                       # a_1 = d (T_1 = {delta_0 w_i^2}, sigma = 1), divided by zeta_K(2) >= 1
    for l in range(2, r + 1):
        u = U(mode, d, l, D, seq)
        if u is None: return None
        Us.append(u)
    if not use_lp: return sum(abs(R[0][j]) * Us[j] for j in range(r))
    c = [s * R[0][j] * Us[j] for j in range(r)]        # variables x_j = a_j / Us_j in [0, 1]
    A, b = [], []
    for j in range(r):
        e = [Fr(0)] * r; e[j] = Fr(1); A.append(e); b.append(Fr(1))
    for n in range(r + 1, LMAX + 1):
        row = [R[n][j] * Us[j] for j in range(r)]
        A.append([-x for x in row]); b.append(Fr(0))   # a_n >= 0
        u = U(mode, d, n, D, seq)
        if u is not None: A.append(row); b.append(u)   # a_n <= #S_n X_n Hbar(X_n)
    return simplex_max(c, A, b)
def excluded(mode, d, t, seq, use_lp=True):
    """True if Siegel's identity is violated for every D >= e^t (monotone in D, see the notes)."""
    D = mp.e ** t; v = value(mode, d, D, seq, use_lp)
    if v is None: return None
    return mpf(v.numerator) / v.denominator < D ** mpf(1.5) / (4 * mpi ** 2) ** d
def threshold(mode, d, seq, use_lp, lo=0.0):
    hi = d * math.log(5000.0)
    if excluded(mode, d, hi, seq, use_lp) is None: return None
    assert excluded(mode, d, hi, seq, use_lp)
    for _ in range(40):
        mid = (lo + hi) / 2
        if excluded(mode, d, mid, seq, use_lp): hi = mid
        else: lo = mid
    return math.exp(hi / d)

def seq_large(d):
    """Prime-ideal norms of a field in which w_i +- w_j are units (Lemma 4.2(4) of the roadmap): every prime ideal
    has norm >= 2d+1 if odd and >= d+1 if even; each p^f is listed floor(d/f) times."""
    return [q for q, p, f in PP if q >= (d + 1 if p == 2 else 2 * d + 1) for _ in range(d // f)]

# ---------- lower bound: pairs w_i +- w_j with congruences ----------
def logc(d, a):
    """log max over unit r in R^d of prod_i r_i^{2a/d} prod_{i<j} |r_i^2 - r_j^2|^{2(1-a)/(d(d-1))}; the maximiser is
    given by the zeros of the Laguerre polynomial L_d^{(alpha)}, alpha = a(d-1)/(1-a) - 1 (Stieltjes).  +1e-9 margin."""
    b = 1 - a; al = a * (d - 1) / b - 1
    z, _ = roots_genlaguerre(d, al); t = np.sort(z) / z.sum()
    s = (a / d) * np.log(t).sum()
    ti, tj = np.meshgrid(t, t, indexing='ij'); iu = np.triu_indices(d, 1)
    s += (2 * b / (d * (d - 1))) * np.log(np.abs(ti - tj)[iu]).sum()
    return s + 1e-9
def classes(q): return q - 1 if q % 2 == 0 else (q - 1) // 2
def mpairs(d, h):                                      # min number of pairs within one class, d units in h classes
    base, r = divmod(d, h); return r * comb(base + 1, 2) + (h - r) * comb(base, 2)
def logL(d, QS, k):
    gain = sum(k[i] * (2 if q % 2 == 0 else 1) * mpairs(d, classes(q)) * math.log(q) for i, q in enumerate(QS))
    gain *= 2 / (d * d * (d - 1))
    f = lambda a: -logc(d, a) + (1 - a) * gain
    lo, hi = 1e-4, 1 - 1e-4; g = (math.sqrt(5) - 1) / 2
    x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo); f1, f2 = f(x1), f(x2)
    for _ in range(70):
        if f1 > f2: hi, x2, f2 = x2, x1, f1; x1 = hi - g * (hi - lo); f1 = f(x1)
        else: lo, x1, f1 = x1, x2, f2; x2 = lo + g * (hi - lo); f2 = f(x2)
    return f((lo + hi) / 2)                            # any a gives a valid bound

# ---------- box covering over the numbers k_q of prime ideals of norm q ----------
def maxk(d, q):
    p, f = PF[q]; return 1 if q == 2 else d // f       # at most one prime ideal of norm 2 (Lemma 4.3)
def cover(mode, d, QS, lo, hi, stats):
    stats[0] += 1
    ex = excluded(mode, d, logL(d, QS, lo) * d, seq_box(d, QS, lo, hi))
    if ex is None: return 'n/a'
    if ex: return None
    if lo == hi: return lo
    i = max(range(len(QS)), key=lambda j: hi[j] - lo[j]); mid = (lo[i] + hi[i]) // 2
    a_hi = list(hi); a_hi[i] = mid; b_lo = list(lo); b_lo[i] = mid + 1
    r = cover(mode, d, QS, lo, a_hi, stats)
    return r if r is not None else cover(mode, d, QS, b_lo, hi, stats)

def hclass2_bar(d, l, X):
    """Refinement of hclass_bar (Lemma classdiv with the actual list of prime-ideal norms).  With n0 principal and
    n1 non-principal prime factors (with multiplicity), r of the latter distinct: the principal part is at most
    P0(n0) as in hclass and has norm >= L0[0]^n0 (principal primes are not above 2 unless 2 is prime); the
    non-principal part is at most prod_{i<r}(1+1/q_(i)) (1+1/q1^2)^(n1-r) - sum_{i<r} 1/q_(i), with q_(i) the
    sorted list seq_large(d) (each p^f listed floor(d/f) times) -- increasing in every 1/q, so the true norms may be
    replaced by these -- and has norm >= prod_{i<r} q_(i) q1^(n1-r).  So h(Y) is the largest value among the
    configurations with threshold <= Y, and X^{1/2} sup_{Y>=X} h(Y) Y^{-1/2} is a maximum over configurations."""
    Q = prime_list(d); q1 = Q[0]
    L0 = sorted(q for q in Q if PF[q][0] != 2) + [2 ** d]
    X = max(mpf(X), mpf(1))
    def P0(n0):
        assert n0 == 0 or L0[n0 - 1] <= L0[0] ** 2
        out = mpf(1)
        for j in range(n0): out *= 1 + 1 / mpf(L0[j])
        return out
    best = mpf(1)                                               # n0 = n1 = 0
    lq1 = math.log(q1)
    for n0 in range(0, l):
        p0 = P0(n0); y0 = mpf(L0[0]) ** n0
        best = max(best, p0 * sqrt(X / max(X, y0)))
        if n0 > l - 2: continue
        n1 = 2
        while True:
            tail = p0 * (1 + 1 / mpf(q1)) ** n1 * sqrt(X / max(X, y0 * mpf(q1) ** n1))
            if tail < best and q1 ** n1 * y0 > X: break        # value <= p0 (1+1/q1)^n1, norm >= y0 q1^n1
            for r in range(1, n1 + 1):
                prod, s, y = mpf(1), mpf(0), y0
                for i in range(r):
                    prod *= 1 + 1 / mpf(Q[i]); s += 1 / mpf(Q[i]); y *= Q[i]
                y *= mpf(q1) ** (n1 - r)
                v = p0 * (prod * (1 + 1 / mpf(q1) ** 2) ** (n1 - r) - s)
                best = max(best, v * sqrt(X / max(X, y)))
            n1 += 1
    return best

if __name__ == '__main__':
    if sys.argv[1] == 'table':
        grh = {int(l.split()[0]): float(l.split()[1]) for l in open('results/etype/odlyzko_bounds.txt')}
        print("# Principal codifferent, L = Z^d.  rho_d: pair lower bound for |Delta|^{1/d} (no congruences).")
        print("# Upper bounds for |Delta|^{1/d}: Siegel's identity with the divisor factor over all prime-ideal norms")
        print("# (at most one of norm 2), without and with the linear programme.  n/a: counts missing.")
        print("# d     GRH    rho_d | classical: Siegel      LP | all forms: Siegel      LP")
        for d in range(2, 44):
            seq = seq_box(d, [2], [1], [1]); out = [f"{d:3d} {grh[d]:7.3f} {math.exp(logL(d, [2], [0])):8.3f} |"]
            for mode in (1, 2):
                for use in (False, True):
                    v = threshold(mode, d, seq, use); out.append("    n/a" if v is None else f"{v:7.2f}")
                out.append("|")
            print(" ".join(out), flush=True)
    elif sys.argv[1] == 'cover':
        QS = [int(x) for x in sys.argv[4].split(',')]
        for d in [int(x) for x in sys.argv[2].split(',')]:
            out = [f"d={d:2d} QS={sys.argv[4]}"]
            for mode in [int(m) for m in sys.argv[3].split(',')]:
                stats = [0]
                r = cover(mode, d, QS, [0] * len(QS), [maxk(d, q) for q in QS], stats)
                out.append(f"{'classical' if mode == 1 else 'all forms'}: " + ("EXCLUDED" if r is None else f"open at k={r}") + f" ({stats[0]} boxes)")
            print("  ".join(out), flush=True)
    elif sys.argv[1] == 'large':
        print("# Principal codifferent, L = Z^d, every prime ideal of norm >= 2d+1 (odd) or >= d+1 (even), Lemma 4.2(4).")
        print("# Linear programme at D = rho_d^d: EXCLUDED, or the least upper bound for |Delta|^{1/d} above rho_d")
        print("# (bisection, monotone for D >= rho_d^d since then X_n >= 1 for n >= 2).  n/a: counts missing.")
        if len(sys.argv) > 2 and sys.argv[2] == 'class':
            CLASS = True
            print("# Siegel's identity for the class [O_K]: divisor factor hclass_bar (principal divisors only, Lemma 8.2).")
        print("#  d    rho_d | classical | all forms")
        for d in range(2, 44):
            t = d * logL(d, [], []); seq = seq_large(d); out = [f"{d:3d} {math.exp(t / d):8.3f} |"]
            for mode in (1, 2):
                ex = excluded(mode, d, t, seq)
                if ex is None: out.append("      n/a")
                elif ex: out.append(" EXCLUDED")
                else: out.append(f"{threshold(mode, d, seq, True, lo=t):9.2f}")
                out.append("|")
            print(" ".join(out), flush=True)
    elif sys.argv[1] in ('amgm', 'exact2'):
        EXACT_T2 = sys.argv[1] == 'exact2'
        # Class identity for [O_K], Lemma 4.2(4), Lemma 6.2 and Lemma 6.3.  For each degree: if the programme does not
        # fail at rho_d^d, take its threshold D_hi, apply Lemma 6.3 with |Delta| <= D_hi (valid on [rho_d^d, D_hi]),
        # recompute the threshold below D_hi, and repeat while it drops.
        CLASS = True
        print("# Class [O_K] identity with Lemmas 4.2(4), 6.2 and 6.3 (near-maximal norms, src/amgm.py).")
        print("# EXCLUDED: the programme fails on [rho_d^d, oo).  Otherwise the final upper bound for |Delta|^{1/d}.")
        print("#  d    rho_d | classical | all forms")
        degs = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else range(6, 44)
        cases = [(None, 0, None)]
        if os.environ.get('CASES'):                 # e.g. CASES=100:0-4,5-8,9-13,14-  (Q*: ranges of s)
            qs, rs = os.environ['CASES'].split(':'); cases = []
            for r in rs.split(','):
                a, b = r.split('-'); cases.append((int(qs), int(a), int(b) if b else None))
            print("# cases: number s of prime ideals of norm < %s in %s; each row is the worst case" % (qs, rs))
        for d in degs:
          worst = None
          for CASE_Q, CASE_SLO, CASE_SHI in cases:
            t0 = d * logL(d, [], []); seq = seq_large(d); out = [f"{d:3d} {math.exp(t0 / d):8.3f} |"]
            for mode in (1, 2):
                AMGM_LOGD = None
                ex = excluded(mode, d, t0, seq)
                if ex is None: out.append("      n/a |"); continue
                hi = t0 if ex else d * math.log(threshold(mode, d, seq, True, lo=t0))
                while not ex:
                    AMGM_LOGD = hi
                    if excluded(mode, d, t0, seq): ex = True; break
                    lo_, hi_ = t0, hi
                    for _ in range(30):
                        mid = (lo_ + hi_) / 2
                        if excluded(mode, d, mid, seq): hi_ = mid
                        else: lo_ = mid
                    if hi_ > hi - 1e-6 * d: break
                    hi = hi_
                AMGM_LOGD = None
                out.append(" EXCLUDED |" if ex else f"{math.exp(hi / d):9.2f} |")
            if len(cases) > 1: print("#   case s in [%s, %s]:" % (CASE_SLO, CASE_SHI), " ".join(out), flush=True)
            val = lambda o: 0.0 if o[-1] == " EXCLUDED |" else float(o[-1].strip(' |'))
            if worst is None or val(out) > val(worst): worst = out
          CASE_Q, CASE_SLO, CASE_SHI = None, 0, None
          print(" ".join(worst), flush=True)
