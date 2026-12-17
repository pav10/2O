# Rerun of the degree 20-23 computations that use the divisor factor of src/prime_cover.py, with the correction for
# repeated prime factors (hsafe): the degree-23 first pass (fast path) and the box covers of every case that the first
# pass does not exclude, in degrees 20-23 (roadmap, Theorem 6.14).  Z + L22 in degree 23 is src/gain_cover.py.
# Run from higher-degree/:  python3 src/rerun_safe.py first23 | covers  -> results/etype/general/safe_*.txt
import sys, re
sys.path.insert(0, 'src')
import general_d20 as GD, prime_cover as PC, zk_general as G
from multiprocessing import Pool
G.LMAXT = 6
COLL = {('A1' * 22 + '+', 22): {4: 231}, ('A1' * 16 + '+', 23): {4: 120}}
def first(args):
    return GD.case(args)
def box(args):
    d, name, n, comps = args
    PC.COLL = COLL.get((name, n), {})
    k, m, R, fm, base, N, K2 = GD.setup(d, n, comps)
    small = GD.small_norms(fm)
    ok, nodes, bad = PC.box_cover(d, m, k, R, N, base, fm, K2, small, log=lambda t: None, cap=60000)
    return f"d={d} k={k:2d} L_0={name:24s} box cover (norms {small}, collisions {PC.COLL}): {nodes} boxes, " + \
        ("EXCLUDED" if ok else f"OPEN at {bad}")
def failing(d):
    """cases of degree d that the rigorous first pass does not exclude"""
    f = f'results/etype/general/safe_first{d}.txt' if d == 23 else f'results/etype/general/d{d}.txt'
    out = []; lat = {(nm, n): c for nm, n, c in GD.lattices()}
    for l in open(f):
        if 'N_2..4' in l and not l.rstrip().endswith('EXCLUDED'):
            k = int(re.search(r'k=\s*(\d+)', l).group(1)); name = re.search(r'L_0=(\S+)', l).group(1)
            if d == 23 and k == 1 and name == 'A1' * 22 + '+': continue       # src/gain_cover.py
            out.append((d, name, d - k, lat[(name, d - k)]))
    return out
if __name__ == '__main__':
    procs = 4
    if sys.argv[1] == 'first23':
        jobs = [(23, name, n, comps) for name, n, comps in GD.lattices() if n <= 23]
        with Pool(procs) as P, open('results/etype/general/safe_first23.txt', 'w') as out:
            out.write("# degree 23, first pass with the repeated-factor correction (src/rerun_safe.py first23)\n")
            for r in P.imap(first, jobs, chunksize=1): out.write(r + '\n'); out.flush(); print(r, flush=True)
    else:
        jobs = sum((failing(d) for d in (20, 21, 22, 23)), [])
        print(len(jobs), 'covers', flush=True)
        with Pool(procs) as P, open('results/etype/general/safe_covers.txt', 'w') as out:
            out.write("# box covers with the repeated-factor correction (src/rerun_safe.py covers)\n")
            for r in P.imap_unordered(box, jobs, chunksize=1): out.write(r + '\n'); out.flush(); print(r, flush=True)
