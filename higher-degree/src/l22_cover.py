# Z + L22 in degree 23 (roadmap, Theorem 6.15): the one-parameter cover of src/gain_cover.py settles every configuration
# of small prime ideals with total gain <= G0; the box cover of src/prime_cover.py (with the repeated-factor
# correction) settles the rest.  Prime ideals of norm 2 and 3 are ramified (Lemma 6.14), at most 11 of each.
# Run from higher-degree/:  python3 src/l22_cover.py [lo] [hi]  -> stdout
import sys, ast, math
sys.path.insert(0, 'src')
import prime_cover as PC, gain_cover as GC, general_d20 as GD, zk_general as G, amgm
G.LMAXT = 6
amgm.THETAS = [round(1 - 0.01 * i, 2) for i in range(1, 99)]      # finer staircase in Lemma 6.3 (any thresholds are valid)
PC.qwin.__defaults__ = (0.001,)
PC.RAM = {2: 2, 3: 2}
d, n, name = 23, 22, 'A1' * 22 + '+'
S = GC.setup(d, n, name, ram=PC.RAM)
ok1, chain, G0 = GC.cover(S, log=lambda t: print(t, flush=True))
print("one-parameter cover: gains up to", round(G0, 2), flush=True)
lat = {(nm, nn): c for nm, nn, c in GD.lattices()}
k, m, R, fm, base, N, K2 = GD.setup(d, n, lat[(name, n)])
small = GD.small_norms(fm)
gains = {q: g for q, g, c in S['items']}
mc = {q: c for q, g, c in S['items']}
lo = ast.literal_eval(sys.argv[1]) if len(sys.argv) > 1 else None
hi = ast.literal_eval(sys.argv[2]) if len(sys.argv) > 2 else None
print(PC.box_cover(d, m, k, R, N, base, fm, K2, small, log=lambda t: print(t, flush=True), cap=200000, maxcount=mc,
                   start_lo=lo, start_hi=hi, skip=(gains, G0 * (1 - 1e-9))), flush=True)
