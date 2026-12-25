# Degree 24, L = Z + O_23 (O_23 the shorter Leech lattice, minimum 3): m(K) = 1 and the only units of norm <= 2 are
# +-1, so neither Lemma 6.12 nor Lemma 6.13 says anything about prime ideals of small norm.  The lower bound comes
# instead from the explicit formula with the prime ideals of small norm (src/poitou.py), which is monotone in their
# numbers; the box cover of src/prime_cover.py over the norms q < 18 uses it at the bottom of each box.
# Run from higher-degree/:  python3 src/z_o23.py  -> stdout
import sys
sys.path.insert(0, 'src')
import prime_cover as PC, general_d20 as GD, zk_general as G, poitou as P
G.LMAXT = 6
d = 24
N = GD.counts(23, 0, 6)                         # theta series of O_23: N_3 = 4600
small = GD.small_norms({})
PC.LOWER_EXTRA = lambda d_, lo: P.rd_lower(d_, {q: c for q, c in lo.items() if c})
base = max(24.0, P.rd_lower(d, {}))
print(f"d=24 L = Z + O_23: N_3..6 = {N[3:]}, small norms {small}, base {base:.4f}", flush=True)
print(PC.box_cover(d, 1, 1, 0, N, base, {}, 0, small, log=lambda t: print(t, flush=True), cap=200000), flush=True)
