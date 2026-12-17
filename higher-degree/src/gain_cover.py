# One-parameter cover over the prime ideals of small norm (roadmap, Theorem 6.15), for L = Z^k + L_0 with m(K) = 1.
# A configuration of prime ideals of small norm (k_q of norm q < QSMALL) has total gain G = sum_q k_q g_q, where g_q is
# what one prime of norm q adds in Lemma 6.13 (prime_cover.pgain: the congruences modulo all powers of p, times log q).
#  * Lower bound L(G): Lemma 6.13 for delta_0 and the K2 squares of units in T_2 (mixed traces), and d (AM-GM).
#  * Upper bound U(G): for N(beta) <= Y the divisor sum is at most prod_{p | beta} N p/(N p - 1) over the DISTINCT prime
#    factors (sum_t N p^-t <= N p/(N p - 1)), whose norms have product <= N(beta) <= Y; the small ones contribute at most
#    M(G) = max prod_q (q/(q-1))^{k_q} over sum k_q g_q <= G (fractional knapsack, an upper bound), the others at most the
#    product over the smallest norms >= QSMALL with product <= Y, each p^f listed floor(d/f) times (the greedy initial
#    segment is the maximum).  Siegel's identity with these bounds.
# Both are monotone in G, so [0, G_max] is covered by intervals [G_j, G_{j+1}] with U(G_{j+1}) < L(G_j).
import sys, math
sys.path.insert(0, 'src')
import zd_principal as Z, zk_general as G, prime_cover as PC, general_d20 as GD, amgm
from mpmath import mp, mpf, log, sqrt
QSMALL = 18
def large_seq(d, fmin):
    seq = []
    for p in range(2, 6000):
        if any(p % r == 0 for r in range(2, int(p ** 0.5) + 1)): continue
        f = fmin.get(p, 1)
        while p ** f < QSMALL: f += 1
        if p ** f < 6000: seq += [p ** f] * (d // f)
    return sorted(seq)
def h_crude(seq, Y):
    out = mpf(1); prod = mpf(1)
    for q in seq:
        if prod * q > Y: break
        prod *= q; out *= mpf(q) / (q - 1)
    return out
def hbar_crude(seq, X):
    X = max(mpf(X), mpf(1)); best = h_crude(seq, X) / sqrt(X); prod = mpf(1); crude = mpf(1)
    for q in seq:
        prod *= q; crude *= mpf(q) / (q - 1)
        if prod <= X: continue
        best = max(best, h_crude(seq, prod) / sqrt(prod))
        if crude / sqrt(prod) < best and q >= 5: break      # q/(q-1)/sqrt(q) < 1 for q >= 3: decreasing from here
    return sqrt(X) * best
def M_of(G_, items):
    """fractional knapsack: max sum k log(q/(q-1)) with sum k g <= G_, 0 <= k <= cap; items = [(q, g, cap)]"""
    val = 0.0; left = G_
    for q, g, cap in sorted(items, key=lambda t: -math.log(t[0] / (t[0] - 1)) / t[1]):
        take = min(cap, left / g); val += take * math.log(q / (q - 1)); left -= take * g
        if left <= 0: break
    return math.exp(val)
def setup(d, n, name, coll=None, ram=None, caps=None):
    lat = {(nm, nn): c for nm, nn, c in GD.lattices()}
    k, m, R, fm, base, N, K2 = GD.setup(d, n, lat[(name, n)])
    assert m == 1
    small = [q for q in GD.small_norms(fm, QSMALL)]
    pts = K2 + 1                                  # delta_0 and the K2 unit squares in T_2
    items = []
    for q in small:
        g = PC.pgain(pts, q, (coll or {}).get(q, 0)) * math.log(q)
        p_, f = Z.PF[q]; cap = d // (f * (ram or {}).get(q, 1))
        if caps and q in caps: cap = min(cap, caps[q])
        items.append((q, g, cap))
    return dict(d=d, k=k, R=R, fm=fm, base=base, N=N, K2=K2, items=items, seq=large_seq(d, fm),
                T={l: G.Tcount(k, N, l) for l in range(3, 7)})
def lower(S, G_):
    return max(S['base'], PC.lower_gain(S['K2'] + 1, 2, S['d'], G_, S=2 * S['K2'] + 1))
def excluded(S, G_, t0):
    """Siegel's identity fails at e^t0 for every configuration of gain <= G_ (window argument as in decide)."""
    Mf = M_of(G_, S['items']); seq = S['seq']; d = S['d']
    G.hbar2 = lambda d_, qo, qe, l, X: Mf * hbar_crude(seq, X)
    ex = lambda t: G.excl(d, S['k'], S['R'], S['T'], mp.e ** t, 3, 2)
    return PC.decide(ex, G, t0, d)
def upper(S, G_):
    Mf = M_of(G_, S['items']); seq = S['seq']; d = S['d']
    G.hbar2 = lambda d_, qo, qe, l, X: Mf * hbar_crude(seq, X)
    ex = lambda t: G.excl(d, S['k'], S['R'], S['T'], mp.e ** t, 3, 2)
    G.LOGD1 = None; a, b = d * math.log(5), d * math.log(300)
    for _ in range(25):
        mid = (a + b) / 2
        if ex(mid): b = mid
        else: a = mid
    th = b
    for _ in range(5):
        G.LOGD1 = PC.qwin(th, d); a, b = d * math.log(5), G.LOGD1
        for _ in range(25):
            mid = (a + b) / 2
            if ex(mid): b = mid
            else: a = mid
        if b > th - 1e-6 * d: break
        th = b
    G.LOGD1 = None
    return math.exp(th / d)
def _main():
    G.LMAXT = 6
    S = setup(23, 22, 'A1' * 22 + '+', ram={2: 2, 3: 2})
    print(S['items'], flush=True)
    for G_ in (0, 200, 500, 1000, 1500, 2000, 3000, 5000, 8000):
        print(G_, round(M_of(G_, S['items']), 3), 'L', round(lower(S, G_), 3), 'U', round(upper(S, G_), 3), flush=True)

def cover(S, log=print):
    """intervals [G_j, G_{j+1}] with U(G_{j+1}) < L(G_j), up to G_max = sum cap g"""
    Gmax = sum(cap * g for q, g, cap in S['items']); Gj = 0.0; out = []
    while Gj < Gmax:
        Lj = lower(S, Gj); t0 = S['d'] * math.log(Lj)
        if not excluded(S, Gj, t0): return False, out, Gj
        a, b = Gj, Gmax                       # largest G' with excluded(S, G', t0), by bisection on [Gj, Gmax]
        if excluded(S, Gmax, t0): a = Gmax
        else:
            for _ in range(14):
                mid = (a + b) / 2
                if excluded(S, mid, t0): a = mid
                else: b = mid
        out.append((Gj, a, Lj)); log(f"  G in [{Gj:.1f}, {a:.1f}]: lower {Lj:.3f}, excluded")
        if a <= Gj + 1e-9: return False, out, Gj
        Gj = a
    return True, out, Gmax

if __name__ == '__main__':
    # python3 src/gain_cover.py  -> Z + L22 in degree 23
    G.LMAXT = 6
    S = setup(23, 22, 'A1' * 22 + '+', ram={2: 2, 3: 2})
    print("d=23 L = Z + L22 (roots 22A1); small norms (q, gain, cap):", [(q, round(g, 1), c) for q, g, c in S['items']], flush=True)
    print(cover(S, log=lambda t: print(t, flush=True)), flush=True)
