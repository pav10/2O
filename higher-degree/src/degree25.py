# Degree 25, classical forms, principal codifferent (roadmap, Section 6).  r_25 = 4.
#  first [nmax] [nmin]: L = Z^k + L_0 with k >= 2, L_0 of rank <= 23 with roots (src/general_d20.py, fast path).
#  box NAME RANK [poitou]: box cover of one such pair (m(K) = 1: no forced collisions).
#  k1first: L = Z + L_0 with L_0 of rank 24 with roots (results/etype/unimod/rank24.txt), Lemma 6.12 from phi24_2.txt.
#  k1box NAME [poitou]: box cover of Z + L_0 for a rank-24 L_0 named as in src/rank24.py.
# Run from higher-degree/:  python3 src/degree25.py MODE ...  -> stdout
import sys, math
sys.path.insert(0, 'src')
import general_d20 as GD, prime_cover as PC, zk_general as G
from multiprocessing import Pool
G.LMAXT = 6
D = 25
def first(args):
    return GD.case(args)
def k1setup(key, fphi):
    import rank24 as RR, poitou as P
    comps = [tuple(c) for c in key[1]]; k = 1
    R = sum(GD.roots(c) for c in comps)
    qe = max([GD.primes(c)[0] for c in comps] + [k + 1]); qo = max([GD.primes(c)[1] for c in comps] + [2 * k + 1])
    fm = {}
    for p in (2, 3, 5, 7, 11, 13, 17):
        f = 1
        while p ** f < (qe if p == 2 else qo): f += 1
        fm[p] = max(f, fphi.get(p, 1))
    rl = [(D / c[1]) * GD.INVG[c] for c in comps if c in GD.INVG]
    base = max([D] + [x * (1 - 1e-6) for x in rl])
    return k, 1, R, fm, base, RR.counts24(R, key[0]), R // 2
def k1names():
    import rank24 as RR
    L = RR.lattices(); seen = {}; names = []
    for key, gram in L:
        rs = str(key[1]) + str(key[0]); seen[rs] = seen.get(rs, 0) + 1
        names.append(RR.name(key, seen[rs] if seen[rs] > 1 else 0))
    return L, names
def k1phi():
    F = {}
    for line in open('results/etype/unimod/phi24_2.txt'):
        if line.startswith('#'): continue
        nm, rest = line.rstrip('\n').rsplit('  ', 1)
        F[nm] = {int(a): int(b) for a, b in (w.split(':') for w in rest.split())}
    return F
def job_k1(args):
    nm, key, fphi = args
    k, m, R, fm, base, N, K2 = k1setup(key, fphi)
    low, res = PC.run_case(D, m, k, R, N, base, fm, None, None, K2, fixed={})
    return f"d={D} k= 1 L_0={nm:28s} N_2..4={N[2:5]} f={[fm[p] for p in (2, 3, 5, 7)]} lower {low:.3f}: {res}"
if __name__ == '__main__':
    if sys.argv[1] == 'first':
        nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 23
        nmin = int(sys.argv[3]) if len(sys.argv) > 3 else 0
        jobs = [(D, name, n, comps) for name, n, comps in GD.lattices() if nmin <= n <= nmax]
        print(f"# degree {D}, first pass, {len(jobs)} pairs (src/degree25.py first {nmax} {nmin})", flush=True)
        with Pool(3) as P:
            for r in P.imap(first, jobs, chunksize=1): print(r, flush=True)
    elif sys.argv[1] == 'box':
        import rerun_safe as RS
        RS.COLL = {}; PC.COLL = {}
        if len(sys.argv) > 4 and sys.argv[4] == 'poitou':
            import poitou as P
            PC.LOWER_EXTRA = lambda d_, lo: P.rd_lower(d_, {q: c for q, c in lo.items() if c})
        lat = {(nm, n): c for nm, n, c in GD.lattices()}
        name, n = sys.argv[2], int(sys.argv[3])
        print(RS.box((D, name, n, lat[(name, n)])), flush=True)
    elif sys.argv[1] == 'k1first':
        L, names = k1names(); F = k1phi()
        only = sys.argv[2].split(',') if len(sys.argv) > 2 else None
        jobs = [(names[i], key, F.get(names[i], {})) for i, (key, g) in enumerate(L) if key[1] and (only is None or names[i] in only)]
        print(f"# degree {D}, k = 1, first pass over Z + L_0 for {len(jobs)} lattices L_0 of rank 24 with roots (src/degree25.py k1first)", flush=True)
        with Pool(3) as P:
            for r in P.imap(job_k1, jobs, chunksize=1): print(r, flush=True)
    elif sys.argv[1] == 'k1box':
        import poitou as P
        L, names = k1names(); F = k1phi()
        i = names.index(sys.argv[2]); key = L[i][0]
        k, m, R, fm, base, N, K2 = k1setup(key, F.get(names[i], {}))
        PC.COLL = {}
        if len(sys.argv) > 3 and sys.argv[3] == 'poitou':
            PC.LOWER_EXTRA = lambda d_, lo: P.rd_lower(d_, {q: c for q, c in lo.items() if c})
        small = GD.small_norms(fm)
        ok, nodes, bad = PC.box_cover(D, m, k, R, N, base, fm, K2, small, log=lambda t: print(t, flush=True), cap=200000)
        print(f"d={D} k= 1 L_0={names[i]:28s} box cover (norms {small}): {nodes} boxes, " + ("EXCLUDED" if ok else f"OPEN at {bad}"), flush=True)
