# Non-principal codifferent with an integral square root g of the class of the codifferent:
# O^vee = lambda g^2 and (g, Tr(lambda xy)) = Z^d.  For g in g with max_j sigma_j(g)^2 <= E, nu -> g^2 nu maps
# T_l injectively to elements lambda c^t M c, M integer-valued psd of trace t <= E l (Theorem 8.10 of
# notes/roadmap-d43.tex), so #T_l <= sum_{t <= E l} #S_t(Z^d).  This script feeds that bound into the exact LP of
# src/zd_principal.py (Siegel's identity with dual certificates) and prints upper bounds for |Delta|^{1/d},
# to be compared with the pair lower bound rho_d (Theorem 5.2 with P empty, valid for ideal lattices).
# Run from higher-degree/:  python3 src/zd_nonprincipal.py  -> results/etype/zd_nonprincipal.txt
import sys, math
sys.path.insert(0, 'src')
import zd_principal as Z
from fractions import Fraction as Fr
from mpmath import mp, mpf, ceil, pi as mpi
import amgm
AMGM_LOGD = None   # log of an upper bound for |Delta|: multiply by the factor of Lemma 6.3 (src/amgm.py)
def fac(d, l, N):
    """Factor of Lemma 6.3 for sum_{nu in T_l} N(nu) <= (l/d)^d #T_l-bound, with #T_l <= N, rounded up; 1 if off."""
    if AMGM_LOGD is None or N is None or N == 0: return mpf(1)
    f = amgm.factor(d, l, AMGM_LOGD, N)[0]
    return min(mpf(1), mpf(f) + mpf(10) ** -12)

def NE(mode, d, l, E):
    """sum_{t=1}^{floor(E l)} #S_t(Z^d), or None if a count is missing."""
    tot = 0
    for t in range(1, int(math.floor(E * l + 1e-12)) + 1):
        n = Z.Ncount(mode, d, t)
        if n is None: return None
        tot += n
    return tot

def UE(mode, d, l, D, seq, E):
    N = NE(mode, d, l, E)
    if N is None: return None
    X = (mpf(l) / d) ** d * D
    if X < 1: return Fr(0)
    return Fr(int(ceil(N * fac(d, l, N) * X * Z.Hbar(seq, X) * (1 + mpf(10) ** -40))))

def value(mode, d, D, seq, E):
    """Upper bound for |Delta|^{3/2}/(4 pi^2)^d: maximise (-1)^d sum_j c_0j a_j subject to 0 <= a_j <= U_j (j <= r_d)
    and 0 <= a_n <= U_n for the higher coefficients a_n = sum_j c_nj a_j (exact LP, certified)."""
    R = Z.rows(d); r = len(R[0]); s = (-1) ** d
    Us = []
    for l in range(1, r + 1):
        u = UE(mode, d, l, D, seq, E)
        if u is None: return None
        Us.append(u)
    if all(u == 0 for u in Us): return Fr(0)
    keep = [j for j in range(r) if Us[j] > 0]
    c = [s * R[0][j] * Us[j] for j in keep]
    A, b = [], []
    for i, j in enumerate(keep):
        e = [Fr(0)] * len(keep); e[i] = Fr(1); A.append(e); b.append(Fr(1))
    for n in range(r + 1, Z.LMAX + 1):
        row = [R[n][j] * Us[j] for j in keep]
        A.append([-x for x in row]); b.append(Fr(0))
        u = UE(mode, d, n, D, seq, E)
        if u is not None: A.append(row); b.append(u)
    return Z.simplex_max(c, A, b)

def excluded(mode, d, t, seq, E):
    D = mp.e ** t; v = value(mode, d, D, seq, E)
    if v is None: return None
    return mpf(v.numerator) / v.denominator < D ** mpf(1.5) / (4 * mpi ** 2) ** d

def rd_floor(d):
    """Below max(d, rho_d) nothing needs checking: rho_d is the lower bound, and X_1 >= 1 there, so every X_l >= 1 and
    the bound is monotone in |Delta| (X H(X) / X^{1/2} nonincreasing)."""
    return max(d, math.exp(Z.logL(d, [], [])))
def threshold(mode, d, seq, E, rdmax=1e6):
    lo, hi = d * math.log(rd_floor(d)), d * math.log(rdmax)
    ex = excluded(mode, d, hi, seq, E)
    if ex is None: return None
    if not ex: return float('inf')
    if excluded(mode, d, lo, seq, E): return math.exp(lo / d)
    for _ in range(40):
        mid = (lo + hi) / 2
        if excluded(mode, d, mid, seq, E): hi = mid
        else: lo = mid
    return math.exp(hi / d)

# ---------- congruences for ideal lattices and covering over the numbers of small prime ideals ----------
# For an orthonormal basis c_i of (g, Tr(lambda xy)) and a prime ideal p of norm q, the residues of the c_i in
# g/pg = F_q fall into classes_ideal(q) classes modulo +-1 (the zero class included); two c_i in one class give
# p | (c_i -+ c_j) g^{-1}, and both signs when q is even.  This is Theorem 5.2 of the notes with one more class.
def classes_ideal(q): return q if q % 2 == 0 else (q - 1) // 2 + 1
def logL_ideal(d, QS, k):
    gain = sum(k[i] * (2 if q % 2 == 0 else 1) * Z.mpairs(d, classes_ideal(q)) * math.log(q) for i, q in enumerate(QS))
    gain *= 2 / (d * d * (d - 1))
    f = lambda a: -Z.logc(d, a) + (1 - a) * gain
    lo, hi = 1e-4, 1 - 1e-4; g = (math.sqrt(5) - 1) / 2
    x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo); f1, f2 = f(x1), f(x2)
    for _ in range(70):
        if f1 > f2: hi, x2, f2 = x2, x1, f1; x1 = hi - g * (hi - lo); f1 = f(x1)
        else: lo, x1, f1 = x1, x2, f2; x2 = lo + g * (hi - lo); f2 = f(x2)
    return f((lo + hi) / 2)
def maxk_ideal(d, q): return d // Z.PF[q][1]

def covered(mode, d, E, QS, lo, hi, t, stats):
    """True if no field with prime-ideal counts in the box [lo, hi] and |Delta| >= e^t survives: either its
    discriminant is below the congruence lower bound, or Siegel's identity fails (monotone in |Delta|)."""
    stats[0] += 1
    T = max(t, d * logL_ideal(d, QS, lo))
    ex = excluded(mode, d, T, Z.seq_box(d, QS, lo, hi), E)
    if ex is None: return None
    if ex: return True
    if lo == hi: return False
    i = max(range(len(QS)), key=lambda j: hi[j] - lo[j]); mid = (lo[i] + hi[i]) // 2
    a_hi = list(hi); a_hi[i] = mid; b_lo = list(lo); b_lo[i] = mid + 1
    r = covered(mode, d, E, QS, lo, a_hi, t, stats)
    if not r: return r
    return covered(mode, d, E, QS, b_lo, hi, t, stats)

def bound_cover(mode, d, E, QS, hi_rd, steps=14):
    """Upper bound for |Delta|^{1/d} with the covering: bisection on log rd between rho_d and hi_rd."""
    full = [maxk_ideal(d, q) for q in QS]; st = [0]
    lo_t, hi_t = d * math.log(math.exp(logL_ideal(d, QS, [0] * len(QS)))), d * math.log(hi_rd)
    if covered(mode, d, E, QS, [0] * len(QS), full, lo_t, st): return math.exp(lo_t / d), st[0]
    for _ in range(steps):
        mid = (lo_t + hi_t) / 2
        if covered(mode, d, E, QS, [0] * len(QS), full, mid, st): hi_t = mid
        else: lo_t = mid
    return math.exp(hi_t / d), st[0]

# ---------- the class identity for C = [D] (Proposition 8.4 of the notes), degrees with r_d = 2 ----------
# S_l = sum_{nu in T_l} a_[D](nu) = sum_{delta in R} N(delta D) A_l(delta).  For a universal form:
#   l = 1: S_1 = sum_{T_1} N(nu D) <= #T_1 X_1                       (condition (1.1): no principal divisor)
#   l = 2: S_2 = sum_{nu in T_1} N(nu D) #I_2(nu)/k(nu) + sum_{T_2^sm} N(nu D) <= #T_1 I_d X_1 + #T_2 X_2
# with I_d the largest #I_2 (Proposition 7.1, for every integral lattice Z^k + L_0, min L_0 >= 2), and for
# l > 2 only a_[D](nu) <= N(nu D) sum_{a | nu D} 1/N a <= X_l prod_{p | nu D} (1 - 1/N p)^{-1}.
# The right side is (-1)^d |Delta|^{3/2} zeta(2; [O]) / (4 pi^2)^d >= |Delta|^{3/2} / (4 pi^2)^d.
from functools import lru_cache
@lru_cache(None)
def roots_max(n):
    """Largest number of roots of a simply laced root system of rank n (sum of A, D, E components)."""
    if n <= 0: return 0
    best = 0
    for m in range(1, n + 1):
        comp = [m * (m + 1)]
        if m >= 4: comp.append(2 * m * (m - 1))
        comp += {6: [72], 7: [126], 8: [240]}.get(m, [])
        best = max(best, max(comp) + roots_max(n - m))
    return best
def I2max(d, mode):
    """Largest #I_2 over integral lattices Z^k + L_0 of rank d with min L_0 >= 2 (c in {0,+-1}; c = 0 if classical)."""
    cs = 1 if mode == 1 else 3
    return max(k + cs * (k * (k - 1) // 2) + (2 * k * (k - 1) + roots_max(d - k)) // 2 for k in range(0, d + 1))
def Hbar2(seq, X):
    """As Z.Hbar, with the factor (1 - 1/q)^{-1} in place of 1 + 1/q."""
    X = max(mpf(X), mpf(1)); lX = mp.log(X); s = mpf(0); P = mpf(1); k = 0
    while k < len(seq) and s + mp.log(seq[k]) <= lX: s += mp.log(seq[k]); P *= mpf(seq[k]) / (seq[k] - 1); k += 1
    best = P / mp.sqrt(X); Pj, sj = P, s
    for j in range(k, len(seq)):
        Pj *= mpf(seq[j]) / (seq[j] - 1); sj += mp.log(seq[j]); v = Pj / mp.e ** (sj / 2); best = max(best, v)
        if seq[j] > 2 and v < best * mpf(10) ** -6: break
    return mp.sqrt(X) * best
def U_cls(mode, d, l, D, seq, E):
    """Upper bound for S_l = sum_{delta in R} N(delta D) A_l(delta) (class of the different), or None.
    The delta of trace mu contribute at most X_mu #T_mu A, with A = #T_mu for mu = l, A = I_d for (mu, l) = (1, 2)
    and d <= 19 (Proposition 7.1 for L_delta), and A <= #T_l otherwise (alpha -> delta alpha is injective into T_l);
    alternatively S_l <= #T_l X_l H'(X_l).  The smaller bound is returned."""
    up = lambda x: Fr(int(ceil(x * (1 + mpf(10) ** -40))))
    Ns = [NE(mode, d, m, E) for m in range(1, l + 1)]
    if Ns[-1] is None: return None
    X = lambda m: (mpf(m) / d) ** d * D
    if X(l) < 1: return Fr(0)
    b1 = Ns[-1] * fac(d, l, Ns[-1]) * X(l) * Hbar2(seq, X(l))
    if any(n is None for n in Ns): return up(b1)
    b2 = mpf(Ns[-1]) * fac(d, l, Ns[-1]) * X(l)
    for m in range(1, l):
        if X(m) < 1: continue
        A = cross_A(d, mode, m, l, Ns[-1])
        b2 += mpf(Ns[m - 1]) * fac(d, m, Ns[m - 1]) * mpf(A.numerator) / A.denominator * X(m)
    return up(min(b1, b2))
def value_cls(mode, d, D, seq, E):
    R = Z.rows(d); r = len(R[0]); s = (-1) ** d
    Us = []
    for l in range(1, r + 1):
        u = U_cls(mode, d, l, D, seq, E)
        if u is None: return None
        Us.append(u)
    if all(u == 0 for u in Us): return Fr(0)
    keep = [j for j in range(r) if Us[j] > 0]
    c = [s * R[0][j] * Us[j] for j in keep]
    A, b = [], []
    for i, j in enumerate(keep):
        e = [Fr(0)] * len(keep); e[i] = Fr(1); A.append(e); b.append(Fr(1))
    for n in range(r + 1, Z.LMAX + 1):
        row = [R[n][j] * Us[j] for j in keep]
        A.append([-x for x in row]); b.append(Fr(0))
        u = U_cls(mode, d, n, D, seq, E)
        if u is not None: A.append(row); b.append(u)
    return Z.simplex_max(c, A, b)
def threshold_cls(mode, d, seq, E, rdmax=1e6):
    def ex(t):
        D = mp.e ** t; v = value_cls(mode, d, D, seq, E)
        if v is None: return None
        return mpf(v.numerator) / v.denominator < D ** mpf(1.5) / (4 * mpi ** 2) ** d
    lo, hi = d * math.log(rd_floor(d)), d * math.log(rdmax)
    e = ex(hi)
    if e is None: return None
    if not e: return float('inf')
    if ex(lo): return math.exp(lo / d)
    for _ in range(40):
        mid = (lo + hi) / 2
        if ex(mid): hi = mid
        else: lo = mid
    return math.exp(hi / d)

# ---------- Delsarte bounds for integral spherical codes ----------
def gegenbauer(d, K, t):
    """P_0..P_K at t (exact rationals), normalised P_k(1) = 1, for the sphere S^{d-1}."""
    P = [Fr(1), Fr(t)]
    for k in range(1, K):
        P.append(((2 * k + d - 2) * t * P[k] - k * P[k - 1]) / (k + d - 2))
    return P
@lru_cache(None)
def code_bound(d, mu, l, K=40):
    """Upper bound (exact, certified by the dual of the LP) for the number of vectors of norm l in an integral lattice
    of rank d and minimum mu (l >= mu).  Distinct vectors y, y' (y' != -y) satisfy |<y, y'>| <= l - mu/2, so the set
    is an antipodal spherical code with inner products in {j/l : |j| <= l - mu/2} and -1.  Delsarte's LP with the
    antipodal symmetry: maximise 2 sum_{a>0} z_a + z_0 subject to 2 + sum z_a (P_k(a) + P_k(-a)) + z_0 P_k(0) >= 0
    for even k <= K; then the number of vectors is at most 2 + the maximum."""
    js = [j for j in range(0, l) if 2 * j <= 2 * l - mu]
    pts = [Fr(j, l) for j in js]
    vals = {a: gegenbauer(d, K, a) for a in pts}
    c = [Fr(1) if a == 0 else Fr(2) for a in pts]
    A, b = [], []
    for k in range(2, K + 1, 2):
        A.append([-(vals[a][k] if a == 0 else 2 * vals[a][k]) for a in pts]); b.append(Fr(2))
    return 2 + Z.simplex_max(c, A, b)
FLOOR = {int(l.split()[0]): Fr(l.split()[1]) for l in open('results/hermite_floor.txt') if not l.startswith('#')}
def floor_min(d, s0):
    """Least lower bound for s/gamma_s^2 over s0 <= s <= d (results/hermite_floor.txt, rounded down to 4 digits)."""
    return min(FLOOR[s] for s in range(s0, d + 1)) if d >= s0 else Fr(10 ** 9)
def cross_A(d, mode, mu, l, Tl):
    """Bound for A_l(delta) = #{alpha in O^+ : Tr(delta alpha) = l}, delta self-minimal of trace mu < l.
    Write alpha = omega^t M omega with M of rank s; the tensor floor gives l >= (s/gamma_s^2) mu.
    If l/mu < min_{2<=s<=d} s/gamma_s^2 and l < 2mu, then s = 1 and alpha = y^2 with y in L_delta of norm l.
    If 2l = 3mu and l/mu < min_{3<=s<=d} s/gamma_s^2, then also s = 2 occurs, exactly for alpha = y1^2 - y1 y2 + y2^2
    with minimal vectors y1, y2 of L_delta, <y1, y2> = mu/2, one alpha for each hexagonal plane; summed over the
    orbits of trace mu these are at most #T_mu C(mu, mu)/6.  For (mu, l) = (1, 2) and d <= 19, Proposition 7.1."""
    best = Fr(Tl)
    q = Fr(l, mu)
    if (mu, l) == (1, 2) and d <= 19: best = min(best, Fr(I2max(d, mode)))
    if l < 2 * mu and q < floor_min(d, 2): best = min(best, code_bound(d, mu, l) / 2)
    elif 2 * l == 3 * mu and q < floor_min(d, 3): best = min(best, code_bound(d, mu, l) / 2 + code_bound(d, mu, mu) / 6)
    return best

def conditional_table():
    """Bounds if the universal form represents every totally positive beta in g^2 with Tr(lambda beta) <= L by a
    vector of g^r (condition (N) over g): then #T_l <= sum_{t <= l} #S_t(Z^d) for l <= L, i.e. E = 1.
    Column 1: L = 12 (all counts available); column 2: L = r_d (rows n > r_d only a_n >= 0)."""
    out = open('results/etype/zd_nonprincipal_conditional.txt', 'w')
    def p(t): print(t, flush=True); out.write(t + '\n')
    p("# Non-principal codifferent, (g, Tr(lambda xy)) = Z^d, classical forms, assuming condition (N) over g for")
    p("# twisted traces <= L (src/zd_nonprincipal.py conditional).  Upper bound for |Delta|^{1/d}; '*' = excluded.")
    p("#  d   rho_d   L=12      L=r_d")
    orig = U_cls
    for d in range(6, 44):
        seq = Z.seq_box(d, [], [], []); rho = math.exp(Z.logL(d, [], [])); r = len(Z.rows(d)[0]); vals = []
        for L in (12, r):
            globals()['U_cls'] = (lambda L_: (lambda mode, d_, l, D, seq_, E: orig(mode, d_, l, D, seq_, E) if l <= L_ else None))(L)
            v = threshold_cls(1, d, seq, 1.0); globals()['U_cls'] = orig
            vals.append("   n/a  " if v is None else f"{v:8.2f}" + ("*" if v <= rho * (1 + 1e-9) else " "))
        p(f"{d:4d} {rho:7.2f} " + "".join(vals))

def glue_table():
    """Theorem 8.15 of the notes: if g = p is a prime ideal of degree 1 and norm p with p^2 D principal and
    (p, Tr(lambda xy)) = Z^d, condition (N) over p holds for all twisted traces l < d/p.  Run the conditional LP
    with L = min(12, largest integer < d/p) and list the primes p for which classical forms are excluded."""
    out = open('results/etype/zd_nonprincipal_glue.txt', 'w')
    def p_(t): print(t, flush=True); out.write(t + '\n')
    p_("# Theorem 8.15 + conditional LP: degrees d and norms p of a degree-1 prime p in a class whose square is [D]^{-1},")
    p_("# with (p, Tr(lambda xy)) = Z^d, for which no classical universal Z-form exists (src/zd_nonprincipal.py glue).")
    p_("# L = min(12, largest integer < d/p) must be >= r_d.  Entries: p:bound for |Delta|^{1/d} (excluded if = rho_d).")
    orig = U_cls
    for d in range(6, 44):
        seq = Z.seq_box(d, [], [], []); rho = math.exp(Z.logL(d, [], [])); r = len(Z.rows(d)[0]); row = []
        for p in (2, 3, 5, 7, 11, 13):
            L = min(12, -(-d // p) - 1)
            if L < r: continue
            globals()['U_cls'] = (lambda L_: (lambda mode, d_, l, D, s_, E: orig(mode, d_, l, D, s_, E) if l <= L_ else None))(L)
            v = threshold_cls(1, d, seq, 1.0); globals()['U_cls'] = orig
            row.append(f"{p}:{v:.2f}" + ("*" if v <= rho * (1 + 1e-9) else ""))
        p_(f"{d:3d} rho_d={rho:6.2f} r_d={r}  " + "  ".join(row))

def lstar_table():
    """L*_d: the least L >= r_d such that condition (N) over g for all twisted traces <= L (counts with E = 1)
    excludes classical forms (Corollary 8.16 of the notes: it suffices that B(p) > L*_d)."""
    out = open('results/etype/zd_nonprincipal_lstar.txt', 'w')
    def p_(t): print(t, flush=True); out.write(t + '\n')
    p_("# L*_d = least L (r_d <= L <= 12) for which condition (N) over g at all twisted traces <= L excludes classical")
    p_("# universal forms with (g, Tr(lambda xy)) = Z^d (src/zd_nonprincipal.py lstar); '-' if no L <= 12 suffices.")
    orig = U_cls
    for d in range(6, 44):
        r = len(Z.rows(d)[0]); seq = Z.seq_box(d, [], [], []); rho = math.exp(Z.logL(d, [], [])); Ls = '-'
        for L in range(r, 13):
            globals()['U_cls'] = (lambda L_: (lambda mode, d_, l, D, s_, E: orig(mode, d_, l, D, s_, E) if l <= L_ else None))(L)
            v = threshold_cls(1, d, seq, 1.0); globals()['U_cls'] = orig
            if v <= rho * (1 + 1e-9): Ls = L; break
        p_(f"{d:3d} r_d={r}  L*={Ls}")

def amgm_bound(mode, d, seq, E, lo_t=None):
    """Least upper bound for |Delta|^{1/d} from both programmes with Lemma 6.3, iterated over the window
    [rd_floor, D_hi]: returns (bound, excluded_at_floor)."""
    global AMGM_LOGD
    AMGM_LOGD = None
    vs = [v for v in (threshold(mode, d, seq, E), threshold_cls(mode, d, seq, E)) if v is not None]
    if not vs: return None, False
    v = min(vs); floor = rd_floor(d); t0 = d * math.log(floor) if lo_t is None else lo_t
    if v == float('inf'): return v, False
    hi = d * math.log(v)
    def ex(t):
        D = mp.e ** t; out = False
        for f in (value, value_cls):
            w = f(mode, d, D, seq, E)
            if w is not None and mpf(w.numerator) / w.denominator < D ** mpf(1.5) / (4 * mpi ** 2) ** d: out = True
        return out
    if hi <= t0 + 1e-9: return math.exp(t0 / d), True
    while True:
        AMGM_LOGD = hi
        if ex(t0): AMGM_LOGD = None; return math.exp(t0 / d), True
        lo_, hi_ = t0, hi
        for _ in range(30):
            mid = (lo_ + hi_) / 2
            if ex(mid): hi_ = mid
            else: lo_ = mid
        if hi_ > hi - 1e-6 * d: break
        hi = hi_
    AMGM_LOGD = None
    return math.exp(hi / d), False
def amgm_table(Es=(2, 3, 4)):
    out = open('results/etype/zd_nonprincipal_amgm.txt', 'w')
    def p(t): print(t, flush=True); out.write(t + '\n')
    p("# Non-principal codifferent, (g, Tr(lambda xy)) = Z^d: as results/etype/zd_nonprincipal.txt, with Lemma 6.3 of the")
    p("# notes (near-maximal norms, src/amgm.py) applied for |Delta| below the established threshold, iterated.")
    p("# Upper bounds for |Delta|^{1/d}; '*' = the programme fails at max(d, rho_d), i.e. the field is excluded.")
    p("#  d   rho_d  mode       " + " ".join(f"E={E:<6}" for E in Es))
    degs = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else range(6, 44)
    for d in degs:
        seq = Z.seq_box(d, [], [], []); rho = math.exp(Z.logL(d, [], []))
        for mode in (1, 2):
            vals = []
            for E in Es:
                v, ex = amgm_bound(mode, d, seq, E)
                vals.append("   n/a  " if v is None else "   >1e6 " if v == float('inf') else f"{v:8.2f}" + ("*" if ex else " "))
            if all(x.strip() == 'n/a' for x in vals): continue
            p(f"{d:4d} {rho:7.2f}  {'classical' if mode == 1 else 'all forms'}  " + "".join(vals))

def cond_amgm(d, L, mode=1):
    """Conditional programme (condition (N) over g up to twisted trace L, E = 1) with Lemma 6.3, iterated over the
    window below the threshold.  Returns (bound, excluded)."""
    global AMGM_LOGD
    orig = globals()['U_cls']
    globals()['U_cls'] = lambda mode_, d_, l, D, s_, E: orig(mode_, d_, l, D, s_, E) if l <= L else None
    try:
        seq = Z.seq_box(d, [], [], []); t0 = d * math.log(rd_floor(d)); AMGM_LOGD = None
        v = threshold_cls(mode, d, seq, 1.0)
        if v is None or v == float('inf'): return v, False
        hi = d * math.log(v)
        if hi <= t0 + 1e-9: return math.exp(t0 / d), True
        def ex(t):
            D = mp.e ** t; w = value_cls(mode, d, D, seq, 1.0)
            return w is not None and mpf(w.numerator) / w.denominator < D ** mpf(1.5) / (4 * mpi ** 2) ** d
        while True:
            AMGM_LOGD = hi
            if ex(t0): return math.exp(t0 / d), True
            lo_, hi_ = t0, hi
            for _ in range(30):
                mid = (lo_ + hi_) / 2
                if ex(mid): hi_ = mid
                else: lo_ = mid
            if hi_ > hi - 1e-6 * d: return math.exp(hi / d), False
            hi = hi_
    finally:
        AMGM_LOGD = None; globals()['U_cls'] = orig
def cond_amgm_table():
    out = open('results/etype/zd_nonprincipal_conditional_amgm.txt', 'w')
    def p(t): print(t, flush=True); out.write(t + '\n')
    p("# As results/etype/zd_nonprincipal_conditional.txt (classical forms, condition (N) over g up to twisted trace L),")
    p("# with Lemma 6.3 of the notes applied below the threshold and iterated.  '*' = excluded.  Also L*_d (least L).")
    p("#  d   rho_d   L=12      L=r_d     L*")
    degs = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else range(6, 44)
    for d in degs:
        rho = math.exp(Z.logL(d, [], [])); r = len(Z.rows(d)[0]); vals = []
        for L in (12, r):
            v, ex = cond_amgm(d, L)
            vals.append("   n/a  " if v is None else f"{v:8.2f}" + ("*" if ex else " "))
        Ls = '-'
        if vals[0].endswith('*'):
            for L in range(r, 13):
                if cond_amgm(d, L)[1]: Ls = L; break
        p(f"{d:4d} {rho:7.2f} " + "".join(vals) + f"   {Ls}")

if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'condamgm':
    cond_amgm_table(); sys.exit()
if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'amgm':
    amgm_table(); sys.exit()
if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'lstar':
    lstar_table(); sys.exit()
if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'glue':
    glue_table(); sys.exit()
if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'conditional':
    conditional_table(); sys.exit()
if __name__ == '__main__':
    out = open('results/etype/zd_nonprincipal.txt', 'w')
    def p(t): print(t, flush=True); out.write(t + '\n')
    p("# Non-principal codifferent, (g, Tr(lambda xy)) = Z^d, g in g with max sigma_j(g)^2 <= E (src/zd_nonprincipal.py).")
    p("# Upper bounds for |Delta|^{1/d}: Siegel's identity summed over classes (sigma, Table 2 of the first run) and for the")
    p("# class of the different (Proposition 8.12 and Lemma 8.13 of the notes); exact LP, all prime-ideal norms.")
    p("# Each entry: min of the two bounds; '*' if it equals rho_d (field excluded).  n/a: psd counts missing")
    p("# (classical t <= 12, all forms t <= 8).")
    Es = [2, 3, 4, 5, 6]          # eta(K) >= 2 by Kronecker's theorem (lem:kronecker in the notes)
    p("#  d   rho_d  mode       " + " ".join(f"E={E:<6}" for E in Es))
    for d in range(2, 44):
        seq = Z.seq_box(d, [], [], [])
        rho = math.exp(Z.logL(d, [], []))
        for mode in (1, 2):
            vals = []
            for E in Es:
                v1 = threshold(mode, d, seq, E); v2 = threshold_cls(mode, d, seq, E)
                vs = [v for v in (v1, v2) if v is not None]
                if not vs: vals.append("   n/a  "); continue
                v = min(vs)
                vals.append("   >1e6 " if v == float('inf') else f"{v:8.2f}" + ("*" if v <= rho * (1 + 1e-9) else " "))
            if all(x.strip() == 'n/a' for x in vals): continue
            p(f"{d:4d} {rho:7.2f}  {'classical' if mode == 1 else 'all forms'}  " + "".join(vals))
    v = threshold_cls(1, 9, Z.seq_box(9, [], [], []), 6.2852)
    p(f"# d = 9, E = 6.2852 (eta of the nonic fields of conductors 133 and 171), classical: |Delta|^(1/9) <= {v:.2f}")
