# Degree 24: box cover of Z + L_0, L_0 of rank 23 with root system 16A1 (m(K) = 1, no forced collisions), with the
# explicit formula (src/poitou.py, Lemma 6.16) as a second lower bound at the lower corner of each box.
# Run from higher-degree/:  python3 src/d24_16A1.py > results/etype/general/d24_16A1.txt
import sys
sys.path.insert(0, 'src')
import general_d20 as GD, prime_cover as PC, zk_general as G, poitou as P
G.LMAXT = 6
PC.COLL = {}
PC.LOWER_EXTRA = lambda d_, lo: P.rd_lower(d_, {q: c for q, c in lo.items() if c})
name, n = 'A1' * 16 + '+', 23
lat = {(nm, nn): c for nm, nn, c in GD.lattices()}
k, m, R, fm, base, N, K2 = GD.setup(24, n, lat[(name, n)])
base = max(base, P.rd_lower(24, {}))
small = GD.small_norms(fm)
print(f"d=24 k={k} L_0={name} m={m} fm={fm} base={base:.4f} K2={K2} small={small}", flush=True)
ok, nodes, bad = PC.box_cover(24, m, k, R, N, base, fm, K2, small, log=lambda t: print(t, flush=True), cap=200000)
print(f"d=24 k= 1 L_0={name} box cover (norms {small}, explicit formula): {nodes} boxes, " + ("EXCLUDED" if ok else f"OPEN at {bad}"), flush=True)
