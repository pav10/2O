# Principal codifferent, classical forms, degrees 20 <= d <= 23: every twisted trace lattice L = Z^k + L_0 with
# min L_0 >= 2 and L_0 != 0 (roadmap, Theorem 6.14).  The lattices L_0 of rank n <= 23 are listed by their root systems:
# n <= 17 from Conway-Sloane (SPLAG Table 16.7), n = 18 from src/rank18_search.gp, 19 <= n <= 23 from
# src/unimod_search.gp and src/unimod_construct.gp (results/etype/unimod/rank*.txt), checked against the numbers in
# Chenevier, arXiv:2410.18788, Table 1.2.  The shorter Leech lattice (n = 23, minimum 3) is Theorem 6.7.
#  * k >= 1, m(K) = 1: the programme of src/zk_general.py.
#  * k = 0, m(K) = 2: the programme of src/rank18.py (T_2, T_3 exact; T_4, T_5, T_6 by multisets).
#  * Prime norms (all / odd): Z^k gives k+1 / 2k+1; A_a gives a+1 / a+1; D_n gives n / 2n-1 (Lemma 6.9); E6, E7, E8
#    give 6 / 9, 8 / 11, 9 / 15 (A5, D5; A7, D6; A8, D8 inside).
#  * Lower bounds: max(d/m(K), (d/k) rho_k, (d/n_R)/g_R) with g_R from results/etype/root_products.txt, and for k = 0
#    Lemma 6.3 applied to the R/2 squares of units in T_2 (as in Theorem 6.7).
#  * Prime norms also from src/prime_phi.py (Lemma 6.12) for k <= 1; failures go to the cover of src/prime_cover.py.
# Run from higher-degree/:  python3 src/general_d20.py 20,21  -> results/etype/general/d20.txt, ...
import sys, math, ast, os
sys.path.insert(0, 'src')
import zd_principal as Z, zk_general as G, rank18 as R18, large_min as LM, amgm
TREECAP = 300                                # nodes per tree cover; beyond this the case is reported open
FAST = True                                  # first pass through src/prime_cover.py (multiset of norms from fm)
G.LMAXT = 6                                  # T_3, ..., T_6 for Z^k + L_0 (rank <= 6 matrices are sums of squares)
from mpmath import mp
from multiprocessing import Pool
def roots(c):
    t, n = c
    return {'A': n * (n + 1), 'D': 2 * n * (n - 1)}.get(t, {6: 72, 7: 126, 8: 240}.get(n))
def primes(c):
    t, n = c
    if t == 'A': return n + 1, n + 1
    if t == 'D': return n, 2 * n - 1
    return {6: (6, 9), 7: (8, 11), 8: (9, 15)}[n]
INVG = {}
for line in open('results/etype/root_products.txt'):
    if line.startswith('#'): continue
    w = line.split(); INVG[(w[0][0], int(w[0][1:]))] = float(w[5])
def phi_f(n, B, comps):
    f = f'results/etype/unimod/phi{n}_{B}.txt'
    if not os.path.exists(f): return {}
    key = str([list(c) for c in comps]).replace("'", '"')
    for line in open(f):
        if line.startswith(key + ' '):
            return dict((int(a), int(b)) for a, b in (w.split(':') for w in line.split() if ':' in w and not w.startswith('#')))
    return {}
def phi_bounds(n, B, comps):
    """(all, odd) prime-norm lower bounds from src/prime_phi.py (Lemma 6.12), or None if not computed."""
    f = f'results/etype/unimod/phi{n}_{B}.txt'
    if not os.path.exists(f): return None
    key = str([list(c) for c in comps]).replace("'", '"')
    for line in open(f):
        if line.startswith(key + ' ') or line.startswith(key + '\t'):
            fs = dict((int(a), int(b)) for a, b in (w.split(':') for w in line.split() if ':' in w and not w.startswith('#')))
            qe = 2 ** fs[2]; qo = min([p ** fs[p] for p in fs if p > 2] + [17])
            return min(qe, qo), qo, qe
    return None
def lattices():
    """(name, rank, components) for every L_0 of rank <= 23 with min >= 2 and nonzero roots."""
    L = [('E8', 8, [('E', 8)]), ('D12+', 12, [('D', 12)]), ('E7^2+', 14, [('E', 7)] * 2), ('A15+', 15, [('A', 15)]),
         ('D8^2+', 16, [('D', 8)] * 2), ('E8^2', 16, [('E', 8)] * 2), ('D16+', 16, [('D', 16)]),
         ('A11E6+', 17, [('A', 11), ('E', 6)]),
         ('A9^2+', 18, [('A', 9)] * 2), ('D6^3+', 18, [('D', 6)] * 3), ('A17A1+', 18, [('A', 17), ('A', 1)]),
         ('D10E7A1+', 18, [('D', 10), ('E', 7), ('A', 1)])]
    for n in range(19, 24):
        f = f'results/etype/unimod/rank{n}.txt'
        if not os.path.exists(f): continue
        for line in open(f):
            if line.startswith('[['):
                comps = [tuple(c) for c in ast.literal_eval(line.strip())]
                L.append((''.join(f'{t}{r}' for t, r in comps) + '+', n, comps))
    return L
def theta(n, b):
    B = LM.theta_basis(n, b + 1)
    return B
def counts(n, R, top):
    B = LM.theta_basis(n, top + 1); a = [1, -2 * n] + ([R - (B[0][2] - 2 * n * B[1][2])] if len(B) > 2 else [])
    assert len(B) <= 3
    N = [sum(a[j] * B[j][b] for j in range(len(B))) for b in range(top + 1)]
    assert N[1] == 0 and N[2] == R, (n, R, N[:3])
    return N
def case(args):
    d, name, n, comps = args
    if FAST:
        import prime_cover as PC
        k, m, R, fm, base, N, K2 = setup(d, n, comps)
        low, res = PC.run_case(d, m, k, R, N, base, fm, None, None, K2, fixed={})
        return f"d={d} k={k:2d} L_0={name:22s} N_2..4={N[2:5]} f={[fm[p] for p in (2, 3, 5, 7)]} lower {low:.3f}: {res}"
    k = d - n; R = sum(roots(c) for c in comps)
    qe = max(primes(c)[0] for c in comps); qo = max(primes(c)[1] for c in comps)
    ph = phi_bounds(n, 3 if k == 0 else 2, comps) if k <= 1 else None
    if ph is not None:                      # Lemma 6.12: thresholds for powers of 2 and for odd prime powers
        qe = max(qe, ph[2]); qo = max(qo, ph[1])
    rootlow = max((d / c[1]) * INVG[c] for c in comps) * (1 - 1e-6)
    if k >= 1:
        qe, qo = max(qe, k + 1, 2), max(qo, 2 * k + 1, 3)
        low = max(d, (d / k) * math.exp(Z.logL(k, [], [])) if k > 1 else d, rootlow)
        N = counts(n, R, 6); T = {l: G.Tcount(k, N, l) for l in range(3, 7)}
        res = G.run(d, k, R, T, low, qo, qe)
    else:
        low = max(d / 2, rootlow, LM.lower_pts(R // 2, 2, d))   # Lemma 6.3 for the R/2 unit squares in T_2
        N = counts(n, R, 6)
        res = run_m2(d, N, low, qo, qe)
    return f"d={d} k={k:2d} L_0={name:22s} N_2..4={N[2:5]} q>={qe}/{qo} lower {low:.3f}: {res}"
def small_norms(fm, top=18):
    out = []
    for p in (2, 3, 5, 7, 11, 13, 17):
        f = fm.get(p, 1)
        while p ** f < top: out.append(p ** f); f += 1
    return sorted(out)
def setup(d, n, comps):
    """common data: k, m, R, residue-degree bounds fm, base lower bound, counts N, number K2 of unit squares in T_2"""
    k = d - n; R = sum(roots(c) for c in comps)
    qe = max(primes(c)[0] for c in comps); qo = max(primes(c)[1] for c in comps)
    if k >= 1: qe, qo = max(qe, k + 1), max(qo, 2 * k + 1)
    fm = {}
    for p in (2, 3, 5, 7, 11, 13, 17):
        f = 1
        while p ** f < (qe if p == 2 else qo): f += 1
        fm[p] = f
    if k <= 1:
        for p, f in phi_f(n, 3 if k == 0 else 2, comps).items(): fm[p] = max(fm[p], f)
    m = 1 if k else 2
    rootlow = max((d / c[1]) * INVG[c] for c in comps) * (1 - 1e-6)
    K2 = R // 2 + k * (k - 1)
    if k >= 1: base = max(d, (d / k) * math.exp(Z.logL(k, [], [])) if k > 1 else d, rootlow)
    else: base = max(d / 2, rootlow, LM.lower_pts(R // 2, 2, d))
    return k, m, R, fm, base, counts(n, R, 6), K2
def cover_case(args):
    """Second pass for a case that fails: Theorem 6.14, the tree cover over the numbers of prime ideals of the small
    norms (< 18), with Lemma 6.13 in the lower bound."""
    import prime_cover as PC
    d, name, n, comps = args
    k, m, R, fm, base, N, K2 = setup(d, n, comps)
    small = small_norms(fm)
    ok, nodes, bad = PC.tree(d, m, k, R, N, base, fm, K2, small, log=lambda t: None, cap=TREECAP)
    if ok: return f"d={d} k={k:2d} L_0={name:22s} tree cover over the norms {small}: {nodes} nodes, EXCLUDED"
    return f"d={d} k={k:2d} L_0={name:22s} tree cover over the norms {small}: open at {bad}"
def run_m2(d, N, low, qo, qe):
    t0 = d * math.log(low); ex = lambda t, : R18.excl18(N, mp.e ** t, qo, qe, d)
    R18.LOGD1 = None; lo, hi = t0, d * math.log(300.0)
    if not ex(hi): return 'fails at 300'
    for _ in range(40):
        mid = (lo + hi) / 2
        if ex(mid): hi = mid
        else: lo = mid
    while True:
        R18.LOGD1 = hi
        if ex(t0): R18.LOGD1 = None; return 'EXCLUDED'
        lo_, hi_ = t0, hi
        for _ in range(40):
            mid = (lo_ + hi_) / 2
            if ex(mid): hi_ = mid
            else: lo_ = mid
        if hi_ > hi - 1e-7 * d: R18.LOGD1 = None; return f'upper {math.exp(hi_ / d):.3f}'
        hi = hi_
if __name__ == '__main__':
    degs = [int(x) for x in sys.argv[1].split(',')]
    procs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    os.makedirs('results/etype/general', exist_ok=True)
    for d in degs:
        jobs = [(d, name, n, comps) for name, n, comps in lattices() if n <= d]
        res = []
        with Pool(procs) as P:
            for r in P.imap(case, jobs, chunksize=1): res.append(r); print(r, flush=True)
            bad = [j for j, r in zip(jobs, res) if not r.endswith('EXCLUDED')]
            for r in P.imap(cover_case, bad, chunksize=1): res.append(r); print(r, flush=True)
        with open(f'results/etype/general/d{d}.txt', 'w') as out:
            out.write(f"# Classical forms, principal codifferent, degree {d}: L = Z^k + L_0, every L_0 != 0 of rank <= {d} with min >= 2\n")
            out.write("# and nonzero roots (src/general_d20.py).  q >= all/odd prime norms; EXCLUDED = Siegel's identity fails at the lower bound.\n")
            for r in res: out.write(r + '\n')
