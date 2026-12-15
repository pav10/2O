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
    return Fr(int(ceil(N * X * Z.Hbar(seq, X) * (1 + mpf(10) ** -40))))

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

def threshold(mode, d, seq, E, rdmax=1e6):
    lo, hi = 0.0, d * math.log(rdmax)
    ex = excluded(mode, d, hi, seq, E)
    if ex is None: return None
    if not ex: return float('inf')
    for _ in range(40):
        mid = (lo + hi) / 2
        if excluded(mode, d, mid, seq, E): hi = mid
        else: lo = mid
    return math.exp(hi / d)

if __name__ == '__main__':
    out = open('results/etype/zd_nonprincipal.txt', 'w')
    def p(s): print(s, flush=True); out.write(s + '\n')
    p("# Non-principal codifferent, (g, Tr(lambda xy)) = Z^d, g in g with max sigma_j(g)^2 <= E (src/zd_nonprincipal.py).")
    p("# Upper bound for |Delta|^{1/d} from Siegel's identity (exact LP), all prime-ideal norms allowed; rho_d = lower bound.")
    p("# Field excluded if bound < rho_d (marked *).  n/a: psd counts missing (classical t <= 12, all forms t <= 8).")
    Es = [1.5, 2, 3, 4, 5, 6]
    p("#  d   rho_d  mode       " + " ".join(f"E={E:<6}" for E in Es))
    for d in range(2, 44):
        seq = Z.seq_box(d, [], [], [])
        rho = math.exp(Z.logL(d, [], []))
        for mode in (1, 2):
            vals = []
            for E in Es:
                v = threshold(mode, d, seq, E)
                vals.append("   n/a  " if v is None else ("   >1e6 " if v == float('inf') else f"{v:8.2f}" + ("*" if v < rho else " ")))
            if all(x.strip() == 'n/a' for x in vals): continue
            p(f"{d:4d} {rho:7.2f}  {'classical' if mode == 1 else 'all forms'}  " + "".join(vals))
    # the four nonic fields of conductors 133, 133, 171 with (g, Tr(lambda xy)) = Z^9 and eta = 6.28514... (nK.gp)
    v = threshold(1, 9, Z.seq_box(9, [], [], []), 6.2852)
    p(f"# d = 9, E = 6.2852 (eta of the nonic fields of conductors 133 and 171), classical: |Delta|^(1/9) <= {v:.2f}")
