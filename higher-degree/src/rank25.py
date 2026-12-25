# Degree 25, k = 0: L = L_0 unimodular of rank 25 without vectors of norm 1 (roadmap, Section 6).  The 368 lattices
# (Chenevier, arXiv:2410.18788, Table 1.2) are found by src/unimod25.gp (results/etype/unimod/rank25.txt); all have
# roots (|X_25^empty| = 0, loc. cit.), so m(K) = 2.  r_25 = 4.  The theta series is determined by N_2 and N_3, which
# the invariant records.  The programme is that of src/rank24.py (src/rank18.py through the fast path of
# src/prime_cover.py), with the explicit formula (src/poitou.py) in the lower bound.
# Run from higher-degree/:  python3 src/rank25.py phi [namesfile] | first [nophi] [names,...] | box NAME  -> stdout
import sys, ast, math
sys.path.insert(0, 'src')
import general_d20 as GD, prime_cover as PC, large_min as LM, prime_phi as PP, zk_general as G, rank24 as RR
import numpy as np
from multiprocessing import Pool
G.LMAXT = 6
D = 25
def counts25(R, N3, top=6):
    B = LM.theta_basis(25, top + 1); assert len(B) == 4
    a = [1, -50]
    a.append(R - (B[0][2] + a[1] * B[1][2]))                    # B[2] = q^2 + ...
    a.append(N3 - sum(a[j] * B[j][3] for j in range(3)))        # B[3] = q^3 + ...
    assert B[2][2] == 1 and B[3][3] == 1 and B[3][2] == 0 and B[2][1] == 0 and B[3][1] == 0
    N = [sum(a[j] * B[j][b] for j in range(4)) for b in range(top + 1)]
    assert N[0] == 1 and N[1] == 0 and N[2] == R and N[3] == N3
    return N
def lattices():
    return RR.load('results/etype/unimod/rank25.txt')
def names_of(L):
    seen = {}; out = []
    for key, gram in L:
        rs = str(key[1]); seen[rs] = seen.get(rs, 0) + 1
        out.append(''.join(f'{t}{r}' for t, r in key[1]) + '+' + (f'#{seen[rs]}' if seen[rs] > 1 else ''))
    return out
def setup(key, fphi):
    import poitou as P
    comps = [tuple(c) for c in key[1]]
    R = sum(GD.roots(c) for c in comps)
    qe = max(GD.primes(c)[0] for c in comps); qo = max(GD.primes(c)[1] for c in comps)
    fm = {}
    for p in (2, 3, 5, 7, 11, 13, 17):
        f = 1
        while p ** f < (qe if p == 2 else qo): f += 1
        fm[p] = max(f, fphi.get(p, 1))
    rl = [(D / c[1]) * GD.INVG[c] for c in comps if c in GD.INVG]
    base = max([D / 2, LM.lower_pts(R // 2, 2, D), P.rd_lower(D, {})] + [x * (1 - 1e-6) for x in rl])
    return R, fm, base, counts25(R, key[2]), R // 2
def readphi():
    F = {}
    for line in open('results/etype/unimod/phi25_3.txt'):
        if line.startswith('#'): continue
        nm, rest = line.rstrip('\n').rsplit('  ', 1)
        F[nm] = {int(a): int(b) for a, b in (w.split(':') for w in rest.split())}
    return F
def job_phi(args):
    i, gram = args
    Z = np.array(PP.short_vectors(gram, 3), dtype=np.int64)
    return i, {p: PP.fmin(Z, p, D)[0] for p in PP.PRIMES}
def job_first(args):
    nm, key, fphi = args
    R, fm, base, N, K2 = setup(key, fphi)
    low, res = PC.run_case(D, 2, 0, R, N, base, fm, None, None, K2, fixed={})
    return f"d={D} k= 0 L_0={nm:28s} N_2..4={N[2:5]} f={[fm[p] for p in (2, 3, 5, 7)]} lower {low:.3f}: {res}"
if __name__ == '__main__':
    L = lattices(); names = names_of(L)
    if sys.argv[1] == 'phi':
        only = [x for x in open(sys.argv[2]).read().split('\n') if x] if len(sys.argv) > 2 else None
        print("# rank 25: least residue degree f(p) of a prime ideal above p, from additive maps nonzero on the vectors of norm <= 3 (src/rank25.py phi)", flush=True)
        with Pool(int(sys.argv[3]) if len(sys.argv) > 3 else 2) as P:
            for i, f in P.imap(job_phi, [(i, g) for i, (k, g) in enumerate(L) if only is None or names[i] in only]):
                print(f"{names[i]}  " + ' '.join(f'{p}:{f[p]}' for p in PP.PRIMES), flush=True)
    elif sys.argv[1] == 'first':
        F = {} if len(sys.argv) > 2 and sys.argv[2] == 'nophi' else readphi()
        only = sys.argv[3].split(',') if len(sys.argv) > 3 else None
        jobs = [(names[i], key, F.get(names[i], {})) for i, (key, g) in enumerate(L) if only is None or names[i] in only]
        print(f"# degree {D}, k = 0, first pass over {len(jobs)} lattices of rank 25 (src/rank25.py first)", flush=True)
        with Pool(2) as P:
            for r in P.imap(job_first, jobs, chunksize=1): print(r, flush=True)
    elif sys.argv[1] == 'box':
        import poitou as P
        i = names.index(sys.argv[2]); key = L[i][0]
        R, fm, base, N, K2 = setup(key, readphi().get(names[i], {}))
        small = GD.small_norms(fm)
        PC.COLL = {}
        PC.LOWER_EXTRA = lambda d_, lo: P.rd_lower(d_, {q: c for q, c in lo.items() if c})
        ok, nodes, bad = PC.box_cover(D, 2, 0, R, N, base, fm, K2, small, log=lambda t: None, cap=60000)
        print(f"d={D} k= 0 L_0={names[i]:28s} box cover (norms {small}): {nodes} boxes, " + ("EXCLUDED" if ok else f"OPEN at {bad}"), flush=True)
