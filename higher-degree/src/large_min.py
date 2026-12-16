# Principal codifferent, lattice L of minimum m = m(K) >= max(2, r_d - 1) (roadmap, Theorem 6.7).  By Lemma 8.2 every
# element of T_m and T_{m+1} is delta_0 x_y^2 with x_y a unit and |y|^2 = m resp. m+1 (classical forms: tensors of rank
# >= 2 have norm >= 2m, by Mordell-Ko for rank <= 5 and Minkowski's bound for gamma_r otherwise), so a_m <= N_m/2 and a_{m+1} <= N_{m+1}/2 (bounds for
# a_l/zeta_K(2)), and no other layer l <= r_d occurs.  Lower bounds: d/m (AM-GM for delta_0), Stark, and Lemma 6.3 for
# the N_l/2 points of T_l of norm exactly 1/|Delta|, pairwise separated by 1/|Delta|.  The theta series of L leaves
# (N_m, N_{m+1}) on a line with integer parameter t, covered by intervals (both bounds are monotone in N_m, N_{m+1}).
# Run from higher-degree/:  python3 src/large_min.py  -> results/etype/large_min.txt
import sys, math
sys.path.insert(0, 'src')
import zd_principal as Z, amgm
from fractions import Fraction as Fr
from mpmath import mpf, mp, pi as mpi, psi, log as mlog
from scipy.optimize import minimize_scalar
mp.dps = 40
def stark(d):
    best = -1e9; s = 1.01
    while s <= 3:
        best = max(best, float(mlog(mpi) - psi(0, mpf(s) / 2) - (2 / mpf(s) + 2 / (mpf(s) - 1)) / d)); s += 0.001
    return math.exp(best) * (1 - 1e-9)
def lower_pts(k, l, d):
    """Lemma 6.3 with theta = (d/l)^d/D: k >= 2 points of T_l of norm 1/D force log D >= Lstar(p) for every p > 0;
    the value at the optimising p is recomputed in mpmath."""
    if k < 2: return 0.0
    def Ls(p, exact=False):
        if exact:
            p_ = mpf(p); q = d * ((k - 1) / mpf(2) + p_) / l; K2 = mpf(k * (k - 1)) / 2
            return (-q * k * l - d * amgm._logM1(k, p_, mlog, mp.loggamma, mp.fsum) + d * (K2 + p_ * k) * mlog(q)) / (K2 + p_ * k)
        q = d * ((k - 1) / 2 + p) / l; K2 = k * (k - 1) / 2
        return (-q * k * l - d * amgm._logM1(k, p) + d * (K2 + p * k) * math.log(q)) / (K2 + p * k)
    r = minimize_scalar(lambda lp: -Ls(math.exp(lp)), bounds=(-10, 12), method='bounded')
    return math.exp(float(Ls(math.exp(r.x), True)) / d) * (1 - 1e-12)
def upper(d, m, Nm, Nm1):
    """Least D^{1/d} from which Siegel's identity fails, with a_m <= Nm/2, a_{m+1} <= Nm1/2 (m+1 <= r_d) and a_n >= 0."""
    R = Z.rows(d); r = len(R[0]); s = (-1) ** d
    U = [Fr(0)] * r; U[m - 1] = Fr(Nm, 2)
    if m + 1 <= r: U[m] = Fr(Nm1, 2)
    keep = [j for j in range(r) if U[j] > 0]
    c = [s * R[0][j] * U[j] for j in keep]
    A, b = [], []
    for i, j in enumerate(keep):
        e = [Fr(0)] * len(keep); e[i] = Fr(1); A.append(e); b.append(Fr(1))
    for n in range(r + 1, Z.LMAX + 1):
        A.append([-R[n][j] * U[j] for j in keep]); b.append(Fr(0))
    v = max(Z.simplex_max(c, A, b), Fr(1, 10 ** 300))
    return float((mpf(v.numerator) / v.denominator * (4 * mpi ** 2) ** d) ** (mpf(2) / 3 / d)) * (1 + 1e-12)
_lc = {}
def lowb(d, m, a, c):
    key = (d, m, a, c)
    if key not in _lc:
        _lc[key] = max(d / m, stark(d) if d not in _st else _st[d], lower_pts(a // 2, m, d), lower_pts(c // 2, m + 1, d))
    return _lc[key]
_st = {}
def RS(d):
    """Rains-Sloane: min L <= 2 floor(d/24) + 2 for unimodular L of rank d, and + 3 if d = 23 (mod 24)."""
    return 2 * (d // 24) + (3 if d % 24 == 23 else 2)
# Theta series of a unimodular lattice of rank d: sum_j a_j theta_3^{d-8j} Delta_8^j (Conway-Sloane, SPLAG 7.7), a_0 = 1.
def _mul(a, b, P):
    c = [0] * P
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:P - i]): c[i + j] += x * y
    return c
def theta_basis(d, P):
    t3 = [0] * P
    for n in range(-P, P + 1):
        if n * n < P: t3[n * n] += 1
    D8 = [0] * P; D8[1] = 1
    for k in range(1, P):
        for e, s in ((2 * k - 1, 8), (4 * k, 8)):
            if e < P:
                f = [0] * P; f[0] = 1; f[e] = -1
                for _ in range(s): D8 = _mul(D8, f, P)
    out = []
    for j in range(d // 8 + 1):
        v = [1] + [0] * (P - 1)
        for _ in range(d - 8 * j): v = _mul(v, t3, P)
        for _ in range(j): v = _mul(v, D8, P)
        out.append(v)
    return out
def theta_line(d, m):
    """(N_m, N_{m+1}) = (u0 + u1 t, v0 + v1 t), t an integer, for every unimodular lattice of rank d and minimum m,
    when the conditions N_1 = ... = N_{m-1} = 0 leave at most one free coefficient (true in all cases used here).
    Returns (u0, u1, v0, v1); u1 = v1 = 0 if the theta series is determined."""
    B = theta_basis(d, m + 2); J = len(B)
    # unknowns a_1..a_{J-1}; equations sum_j a_j B_j[n] = -B_0[n] for 1 <= n < m.  B_j[n] = 0 for n < j, B_j[j] = 1.
    assert J - 1 <= m, 'more than one free coefficient'
    a = [Fr(1)] + [Fr(0)] * (J - 1)
    for n in range(1, min(m, J)):                       # triangular: solve for a_n
        a[n] = -sum(a[j] * B[j][n] for j in range(n))
    free = J - 1 >= m                                   # a_m free (only if J - 1 = m)
    u0 = sum(a[j] * B[j][m] for j in range(min(m, J))); v0 = sum(a[j] * B[j][m + 1] for j in range(min(m, J)))
    u1, v1 = (Fr(B[m][m]), Fr(B[m][m + 1])) if free else (Fr(0), Fr(0))
    return int(u0), int(u1), int(v0), int(v1)
def cover_line(d, m, t0, t1, L, stats):
    """True if every t in [t0, t1] is excluded, with N_m = u0 + u1 t, N_{m+1} = v0 + v1 t (u1 = 1)."""
    u0, u1, v0, v1 = L; stats[0] += 1
    Nm = (u0 + u1 * t0, u0 + u1 * t1); Nn = sorted((v0 + v1 * t0, v0 + v1 * t1))
    if upper(d, m, Nm[1], max(Nn[1], 0)) < lowb(d, m, Nm[0], max(Nn[0], 0)): return True
    if t0 == t1: return False
    mid = (t0 + t1) // 2
    return cover_line(d, m, t0, mid, L, stats) and cover_line(d, m, mid + 1, t1, L, stats)
if __name__ == '__main__':
    out = open('results/etype/large_min.txt', 'w')
    def p(t): print(t, flush=True); out.write(t + '\n')
    p("# Principal codifferent, lattices of minimum m >= max(2, r_d - 1): (N_m, N_{m+1}) from the theta series")
    p("# sum_j a_j theta_3^{d-8j} Delta_8^j with N_1 = ... = N_{m-1} = 0, N_m >= 2, N_{m+1} >= 0: all values excluded?")
    p("# Classical forms (src/large_min.py).  Only the minima")
    p("# allowed by Rains-Sloane are listed: m <= 2 for d <= 22, m <= 3 for d = 23, m <= 4 for 24 <= d <= 43.")
    degs = [int(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else range(14, 44)
    for d in degs:
        _st[d] = stark(d); r = len(Z.rows(d)[0])
        for m in range(max(2, r - 1), min(r, RS(d)) + 1):
            L = theta_line(d, m); u0, u1, v0, v1 = L
            if m + 1 > r: v0 = v1 = 0
            L = (u0, u1, v0, v1)
            if u1 == 0:
                t0 = t1 = 0; desc = f"theta determined: N_m = {u0}, N_m+1 = {v0}"
            else:   # N_m >= 2, N_{m+1} >= 0
                assert u1 == 1 and v1 < 0
                t0 = 2 - u0; t1 = v0 // (-v1) if v1 else 10 ** 9
                desc = f"N_m = {u0} + t, N_m+1 = {v0} - {-v1}t, {t0} <= t <= {t1}"
            stats = [0]; ok = cover_line(d, m, t0, t1, L, stats) if t0 <= t1 else True
            p(f"d={d:2d} r_d={r} m={m}: {desc}: " + ("EXCLUDED" if ok else "open") + f" ({stats[0]} intervals)")
