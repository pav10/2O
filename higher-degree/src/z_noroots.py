# L = Z^k + L_0 with L_0 without roots (O_23: shorter Leech lattice; L24: Leech lattice; O24: odd Leech lattice):
# m(K) = 1, the units of norm <= 2 are those of Z^k, and the lower bound comes from the explicit formula with the prime
# ideals of small norm (src/poitou.py, Lemma 6.16) at the bottom of each box of the cover of src/prime_cover.py.
# Generalises src/z_o23.py.  Run from higher-degree/:  python3 src/z_noroots.py d k O23|L24|O24  -> stdout
import sys, math
sys.path.insert(0, 'src')
import prime_cover as PC, general_d20 as GD, zk_general as G, poitou as P
G.LMAXT = 6
d, k, which = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
if which == 'O23': N = GD.counts(23, 0, 6)
else:
    import rank24 as RR
    N = RR.counts24(0, which == 'L24')
fm = {}
for p in (2, 3, 5, 7, 11, 13, 17):                # Proposition 6.6(4) for the summand Z^k: norms >= k + 1, odd >= 2k + 1
    f = 1
    while p ** f < (k + 1 if p == 2 else 2 * k + 1): f += 1
    fm[p] = f
small = GD.small_norms(fm)
K2 = k * (k - 1)
PC.LOWER_EXTRA = lambda d_, lo: P.rd_lower(d_, {q: c for q, c in lo.items() if c})
base = max(float(d), P.rd_lower(d, {}))
print(f"d={d} L = Z^{k} + {which}: N_2..6 = {N[2:]}, small norms {small}, base {base:.4f}", flush=True)
ok, nodes, bad = PC.box_cover(d, 1, k, 0, N, base, fm, K2, small, log=lambda t: print(t, flush=True), cap=200000)
print(f"d={d} k={k} L_0={which}: box cover with the explicit formula, {nodes} boxes, " + ("EXCLUDED" if ok else f"OPEN at {bad}"), flush=True)
