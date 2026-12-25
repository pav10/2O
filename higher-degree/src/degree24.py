# Degree 24, classical forms, principal codifferent (roadmap, Section 6): the first pass over L = Z^k + L_0 with
# k >= 1 and L_0 of rank <= 23 (min >= 2, nonzero roots), through src/general_d20.py (FAST path of src/prime_cover.py:
# repeated-factor correction and higher congruences).  Z + O_23 (shorter Leech, no roots) and k = 0 are separate.
# Run from higher-degree/:  python3 src/degree24.py first [nmax] [nmin]  -> stdout
import sys
sys.path.insert(0, 'src')
import general_d20 as GD
from multiprocessing import Pool
def first(args):
    return GD.case(args)
if __name__ == '__main__':
    if sys.argv[1] == 'first':
        nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 23
        nmin = int(sys.argv[3]) if len(sys.argv) > 3 else 0
        jobs = [(24, name, n, comps) for name, n, comps in GD.lattices() if nmin <= n <= nmax]
        print(f"# degree 24, first pass, {len(jobs)} pairs (src/degree24.py first {nmax} {nmin})", flush=True)
        with Pool(3) as P:
            for r in P.imap(first, jobs, chunksize=1): print(r, flush=True)
    if sys.argv[1] == 'box':                      # python3 src/degree24.py box NAME RANK: box cover of one pair
        # k >= 1 here, so m(K) = 1 and only vectors of norm <= 2 give units: no forced collisions (the tables of
        # src/rerun_safe.py use vectors of norm 3 and hold only for m(K) = 2)
        import rerun_safe as RS, prime_cover as PC
        RS.COLL = {}; PC.COLL = {}
        if len(sys.argv) > 4 and sys.argv[4] == 'poitou':      # the explicit formula as a second lower bound per box
            import poitou as P
            PC.LOWER_EXTRA = lambda d_, lo: P.rd_lower(d_, {q: c for q, c in lo.items() if c})
        lat = {(nm, n): c for nm, n, c in GD.lattices()}
        name, n = sys.argv[2], int(sys.argv[3])
        print(RS.box((24, name, n, lat[(name, n)])), flush=True)
