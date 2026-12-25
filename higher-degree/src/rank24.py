# Degree 24, k = 0: L = L_0 unimodular of rank 24 without vectors of norm 1 (roadmap, Section 6).  The lattices are
# the 156 odd ones and the 24 Niemeier lattices (Chenevier, arXiv:2410.18788, Table 1.2; Niemeier), found by
# src/unimod24.gp (results/etype/unimod/rank24.txt).  The Leech lattice (minimum 4 >= r_24 - 1) is
# Theorem 6.7.  The theta series is determined by the number of roots: an odd lattice has shadow without vectors of
# norm 0, so a_3 = 0 and N_3 = 4096; an even one has N_3 = 0.
#  * lattices with roots: m(K) = 2, the programme of src/rank18.py (now for r_24 = 5 layers) through the fast path of
#    src/prime_cover.py, with the prime-norm bounds of the root system and of Lemma 6.12 (each Gram matrix separately,
#    since the root system no longer determines the lattice).
#  * the odd Leech lattice: m(K) = 3, T_3 and T_4 exact, Lemma 6.3 for the 2048 unit squares in T_3.
# Run from higher-degree/:  python3 src/rank24.py phi | first | oddleech  -> stdout
import sys, ast, math
sys.path.insert(0, 'src')
import general_d20 as GD, prime_cover as PC, rank18 as R18, large_min as LM, prime_phi as PP, zk_general as G
import numpy as np
from mpmath import mp
from multiprocessing import Pool
G.LMAXT = 6
def load(f):
    """[(key, gram)] with key = [even, root system, N_3, invariant]"""
    L = open(f).read().split('\n')[1:]
    return [(ast.literal_eval(L[i].replace("]~", "]")), L[i + 1]) for i in range(0, len(L) - 1, 2) if L[i].startswith('[')]
def lattices():
    out = []
    return load('results/etype/unimod/rank24.txt')
def name(key, dup):
    s = ''.join(f'{t}{r}' for t, r in key[1]) + ('' if key[0] else '+')
    return s + (f'#{dup}' if dup else '') + (' (even)' if key[0] else '')
def counts24(R, even, top=6):
    B = LM.theta_basis(24, top + 1); a = [1, -48, R - (B[0][2] - 48 * B[1][2])]
    N = [sum(a[j] * B[j][b] for j in range(3)) for b in range(top + 1)]
    if even:
        a3 = -N[3] // B[3][3]; N = [N[b] + a3 * B[3][b] for b in range(top + 1)]
    assert N[1] == 0 and N[2] == R and N[3] == (0 if even else 4096)
    return N
def phi(gram, B=3):
    Z = np.array(PP.short_vectors(gram, B), dtype=np.int64)
    return {p: PP.fmin(Z, p, 24)[0] for p in PP.PRIMES}
def setup(key, fphi):
    comps = [tuple(c) for c in key[1]]; d = 24
    R = sum(GD.roots(c) for c in comps)
    qe = max(GD.primes(c)[0] for c in comps); qo = max(GD.primes(c)[1] for c in comps)
    fm = {}
    for p in (2, 3, 5, 7, 11, 13, 17):
        f = 1
        while p ** f < (qe if p == 2 else qo): f += 1
        fm[p] = max(f, fphi.get(p, 1))
    rl = [(d / c[1]) * GD.INVG[c] for c in comps if c in GD.INVG]     # certified g_R (A_1-A_23, D_4-D_23, E_6-E_8)
    import poitou as P
    base = max([d / 2, LM.lower_pts(R // 2, 2, d), P.rd_lower(d, {})] + [x * (1 - 1e-6) for x in rl])
    return R, fm, base, counts24(R, key[0]), R // 2
def job_phi(args):
    i, key, gram = args
    return i, phi(gram)
def job_first(args):
    i, nm, key, fphi = args
    R, fm, base, N, K2 = setup(key, fphi)
    low, res = PC.run_case(24, 2, 0, R, N, base, fm, None, None, K2, fixed={})
    return f"d=24 k= 0 L_0={nm:28s} N_2..4={N[2:5]} f={[fm[p] for p in (2, 3, 5, 7)]} lower {low:.3f}: {res}"
if __name__ == '__main__':
    L = lattices(); seen = {}; names = []
    for key, gram in L:
        rs = str(key[1]) + str(key[0]); seen[rs] = seen.get(rs, 0) + 1
        names.append(name(key, seen[rs] if seen[rs] > 1 else 0))
    if sys.argv[1] == 'phi':                         # -> results/etype/unimod/phi24_3.txt (one line per lattice, in order)
        print("# rank 24: least residue degree f(p) of a prime ideal above p, from additive maps nonzero on the vectors of norm <= 3, one line per lattice of rank24.txt", flush=True)
        only = [x for x in open(sys.argv[2]).read().split('\n') if x] if len(sys.argv) > 2 else None    # names, e.g. the failures of 'first'
        with Pool(3) as P:
            for i, f in P.imap(job_phi, [(i, k, g) for i, (k, g) in enumerate(L) if only is None or names[i] in only]):
                print(f"{names[i]}  " + ' '.join(f'{p}:{f[p]}' for p in PP.PRIMES), flush=True)
    elif sys.argv[1] == 'first':
        F = {}
        nophi = len(sys.argv) > 2 and sys.argv[2] == 'nophi'   # first try with the root-system bounds alone
        for line in ([] if nophi else open('results/etype/unimod/phi24_3.txt')):
            if line.startswith('#'): continue
            nm, rest = line.rstrip('\n').rsplit('  ', 1)
            F[nm] = {int(a): int(b) for a, b in (w.split(':') for w in rest.split())}
        only = sys.argv[3].split(',') if len(sys.argv) > 3 else None
        jobs = [(i, names[i], key, F.get(names[i], {})) for i, (key, g) in enumerate(L) if key[1] and (only is None or names[i] in only)]
        print(f"# degree 24, k = 0, first pass over {len(jobs)} lattices with roots (src/rank24.py first)", flush=True)
        with Pool(3) as P:
            for r in P.imap(job_first, jobs, chunksize=1): print(r, flush=True)
    elif sys.argv[1] == 'oddleech':                  # m(K) = 3: T_3, T_4 exact
        import poitou as P
        N = counts24(0, False); d = 24
        i = [j for j, (k, g) in enumerate(L) if k[0] == 0 and not k[1]][0]
        Zs = np.array(PP.short_vectors(L[i][1], 4), dtype=np.int64)    # units: the vectors of norm <= m(K) + 1 = 4
        fm = {p: PP.fmin(Zs, p, 24)[0] for p in PP.PRIMES}             # Lemma 6.12
        print(f"odd Leech: {len(Zs)} vector pairs of norm <= 4, residue degrees >= {fm}", flush=True)
        seq = PC.make_seq_multi(d, fm, {})
        R18.hbar_m2 = lambda d_, qo, qe, l, X, m=3: PC.hbar_gen(seq, l, m, False, X)
        low = max(d / 3, LM.lower_pts(N[3] // 2, 3, d), P.rd_lower(d, {}))
        ex = lambda t: R18.excl18(N, mp.e ** t, 3, 2, d, m=3)
        res = PC.decide(ex, R18, d * math.log(low), d)
        print(f"d=24 k= 0 L_0=odd Leech (m = 3) N_3..6={N[3:]} lower {low:.3f}: {'EXCLUDED' if res else 'open'}", flush=True)
    elif sys.argv[1] == 'box':                       # python3 src/rank24.py box NAME: box cover over the small norms,
        import poitou as P                           # Lemma 6.13 and the explicit formula at the bottom of each box
        F = {}
        for line in open('results/etype/unimod/phi24_3.txt'):
            if line.startswith('#'): continue
            nm, rest = line.rstrip('\n').rsplit('  ', 1)
            F[nm] = {int(a): int(b) for a, b in (w.split(':') for w in rest.split())}
        i = names.index(sys.argv[2]); key = L[i][0]
        R, fm, base, N, K2 = setup(key, F[names[i]])
        small = GD.small_norms(fm)
        PC.COLL = {}
        PC.LOWER_EXTRA = lambda d_, lo: P.rd_lower(d_, {q: c for q, c in lo.items() if c})
        ok, nodes, bad = PC.box_cover(24, 2, 0, R, N, base, fm, K2, small, log=lambda t: None, cap=60000)
        print(f"d=24 k= 0 L_0={names[i]:28s} box cover (norms {small}): {nodes} boxes, " + ("EXCLUDED" if ok else f"OPEN at {bad}"), flush=True)
