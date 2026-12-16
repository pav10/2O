# Cover over the number of prime ideals of a given small norm (roadmap, Lemma 6.13 and Theorem 6.14).
#  * Upper bound: Lemma 6.2 with an explicit multiset of admissible prime-ideal norms (each norm p^f listed
#    floor(d/f) times, except that the norm q0 under consideration is listed exactly k0 times), the character bound in
#    Hoelder form for distinct norms, and Lemma 8.2 (at most l - m principal prime factors; none above 2 if m = 1).
#  * Lower bound: Lemma 6.3 for K squares of units in T_l, with the separation improved by the k0 prime ideals of norm
#    q0: two such squares delta_0 x^2, delta_0 x'^2 with x = +-x' mod p differ by an element of delta_0 p (of
#    delta_0 p^2 if p | 2), and the K points fall into at most c = (q0 - 1)/2 classes (q0 - 1 if q0 is even).
import sys, math
sys.path.insert(0, 'src')
import zd_principal as Z, zk_lattice as ZK, zk_general as G, rank18 as R18, large_min as LM, amgm
from mpmath import mp, mpf, log, sqrt
def make_seq_multi(d, fmin, fixed, pmax=6000):
    """As make_seq, with exactly fixed[q] prime ideals of norm q for each q in fixed (several q above one p allowed,
    always the smallest admissible ones: then the other prime ideals above p have larger residue degree)."""
    seq = []; byp = {}
    for q, k in fixed.items(): byp.setdefault(Z.PF[q][0], []).append((Z.PF[q][1], q, k))
    for p in range(2, pmax):
        if any(p % r == 0 for r in range(2, int(p ** 0.5) + 1)): continue
        f = fmin.get(p, 1); budget = d
        for g, q, k in sorted(byp.get(p, [])):
            seq += [q] * k; budget -= g * k; f = max(f, g + 1)
        if p ** f < pmax and budget > 0: seq += [p ** f] * (budget // f)
    return sorted(seq)
def make_seq(d, fmin, q0, k0, pmax=6000):
    """Norms of the prime ideals, as a multiset dominating every admissible configuration: above p the residue degrees
    are at least fmin[p] (default 1) and sum to at most d, so floor(d/f) copies of p^f, f = fmin[p], dominate.  For the
    prime p0 of q0 = p0^g there are exactly k0 prime ideals of norm q0 and the others have degree > g."""
    p0, g = Z.PF[q0]; seq = []
    for p in range(2, pmax):
        if any(p % r == 0 for r in range(2, int(p ** 0.5) + 1)): continue
        f = fmin.get(p, 1)
        if p == p0:
            seq += [q0] * k0; f = max(f, g + 1); budget = d - g * k0
        else:
            budget = d
        if p ** f < pmax: seq += [p ** f] * (budget // f)
    return sorted(seq)
def E(x, n): return ((1 + x) ** n + (1 - x) ** n) / 2
def hgen(seq, l, m, no2, Y):
    """bound for sum_{c | beta, c principal} 1/N c, N(beta) <= Y, prime norms from seq (sorted)"""
    Y = mpf(Y); xs = []; prod = mpf(1)
    for q in seq:
        if prod * q > Y: break
        prod *= q; xs.append((1 / mpf(q), q))
    kk = len(xs); best = mpf(1)
    xp = [x for x, q in xs if not (no2 and Z.PF[q][0] == 2)]      # principal primes: not above 2 if m = 1
    for n0 in range(0, min(l - m, len(xp), kk) + 1):
        for n1 in [0] + list(range(2, kk - n0 + 1)):
            if n1 >= 2 and n0 > l - m - 1: continue
            v = mpf(1)
            for x in xp[:n0]: v *= 1 + x
            if n1:
                w = mpf(1)
                for x, q in xs[:n1]: w *= E(x, n1) ** (mpf(1) / n1)
                v *= w
            best = max(best, v)
    return best
def hbar_gen(seq, l, m, no2, X):
    X = max(mpf(X), mpf(1)); best = hgen(seq, l, m, no2, X) / sqrt(X)
    prod = mpf(1); crude = mpf(1)
    for q in seq:
        prod *= q; crude *= 1 + 1 / mpf(q)
        if prod <= X: continue
        best = max(best, hgen(seq, l, m, no2, prod) / sqrt(prod))
        if crude / sqrt(prod) < best and q >= 3: break     # every later value is below crude/sqrt(prod)
    return sqrt(X) * best
def collisions(K, c):
    a, b = divmod(K, c)
    return b * math.comb(a + 1, 2) + (c - b) * math.comb(a, 2)
def lower_gain(K, l, d, gain):
    """Lemma 6.3 for K points of T_l of norm 1/|Delta| whose pairwise products |N(nu - nu')| exceed 1/|Delta| by the
    total factor e^gain: then (C(K,2) + pK) log|Delta| >= d (C(K,2) + pK) log q - d m_K(p) - qKl + gain."""
    from scipy.optimize import minimize_scalar
    from mpmath import mpf as M, log as mlog, loggamma
    def Ls(p, exact=False):
        if exact:
            p_ = M(p); q = d * ((K - 1) / M(2) + p_) / l; K2 = M(K * (K - 1)) / 2
            return (-q * K * l - d * amgm._logM1(K, p_, mlog, loggamma, mp.fsum) + d * (K2 + p_ * K) * mlog(q) + gain) / (K2 + p_ * K)
        q = d * ((K - 1) / 2 + p) / l; K2 = K * (K - 1) / 2
        return (-q * K * l - d * amgm._logM1(K, p) + d * (K2 + p * K) * math.log(q) + gain) / (K2 + p * K)
    r = minimize_scalar(lambda lp: -Ls(math.exp(lp)), bounds=(-10, 12), method='bounded')
    return math.exp(float(Ls(math.exp(r.x), True)) / d) * (1 - 1e-12)
COLL = {}     # {q: least number of colliding pairs among the K2 points for every admissible residue map (prime_phi)}
def run_case(d, m, k, R, N, base_low, fmin, q0, k0, K2pts, qodd=3, qeven=2, fixed=None):
    """m = 1: L = Z^k + L_0 (zk_general); m = 2: L = L_0 (rank18).  Returns (lower, result).  fixed: {q: count} for
    several norms at once (then q0, k0 are ignored)."""
    if fixed is None: fixed = {q0: k0}
    seq = make_seq_multi(d, fmin, fixed)
    gain = 0
    for q, kq in fixed.items():
        c = q - 1 if q % 2 == 0 else (q - 1) // 2
        e = 2 if q % 2 == 0 else 1
        gain += kq * max(collisions(K2pts, c), COLL.get(q, 0)) * e * math.log(q)
    low = max(base_low, lower_gain(K2pts, 2, d, gain))
    if m == 1:
        G.hbar2 = lambda d_, qo, qe, l, X: hbar_gen(seq, l, 1, True, X)
        T = {l: G.Tcount(k, N, l) for l in range(3, 7)}
        ex = lambda t: G.excl(d, k, R, T, mp.e ** t, qodd, qeven)
        mod = G
    else:
        R18.hbar_m2 = lambda d_, qo, qe, l, X, m=2: hbar_gen(seq, l, 2, False, X)
        ex = lambda t: R18.excl18(N, mp.e ** t, qodd, qeven, d)
        mod = R18
    # fast certificate (the window argument of Section 6 with a guessed end point D_1 = (r low)^d): without Lemma 6.3
    # the identity fails for all |Delta| >= D_1, and with Lemma 6.3 valid up to D_1 it fails at the lower bound
    t0 = d * math.log(low)
    for r in (1.03, 1.08, 1.15, 1.3):
        t1 = t0 + d * math.log(r)
        mod.LOGD1 = None
        if not ex(t1): continue
        mod.LOGD1 = t1
        ok = ex(t0); mod.LOGD1 = None
        if ok: return low, 'EXCLUDED'
    if m == 1:
        res = G.run(d, k, R, T, low, qodd, qeven)
    else:
        import general_d20 as GD
        res = GD.run_m2(d, N, low, qodd, qeven)
    return low, res

class Cap(Exception): pass
def tree(d, m, k, R, N, base, fmin, K2, small, log=print, top=None, cap=None):
    """Cover over the numbers of prime ideals of the small norms (increasing): a node fixes the counts of the first j
    norms, the others are free; a node that fails branches over the next norm.  Returns (True, nodes) or (False, node)."""
    nodes = [0]
    def budget(fixed, q):
        p, g = Z.PF[q]
        used = sum(Z.PF[r][1] * c for r, c in fixed.items() if Z.PF[r][0] == p)
        return (d - used) // g
    def rec(fixed, j):
        nodes[0] += 1
        if cap is not None and nodes[0] > cap: raise Cap
        low, res = run_case(d, m, k, R, N, base, fmin, None, None, K2, fixed=fixed)
        if res == 'EXCLUDED': return True, None
        if j == len(small): return False, (dict(fixed), low, res)
        q = small[j]
        for c in range(0, budget(fixed, q) + 1):
            ok, bad = rec({**fixed, q: c}, j + 1)
            if not ok: return False, bad
        return True, None
    try:
        if top is None:
            ok, bad = rec({}, 0)
        else:                                   # cover only these counts of the first norm
            ok, bad = True, None
            for c in top:
                ok, bad = rec({small[0]: c}, 1)
                log(f"  {small[0]}: {c} -> {ok} ({nodes[0]} nodes)")
                if not ok: break
    except Cap:
        return False, nodes[0], 'node cap reached'
    return ok, nodes[0], bad
    except Cap:
        return False, nodes[0], 'node cap reached'
    if top is None:
        pass
    else:                                       # cover only these counts of the first norm
        ok, bad = True, None
        for c in top:
            ok, bad = rec({small[0]: c}, 1)
            log(f"  {small[0]}: {c} -> {ok} ({nodes[0]} nodes)")
            if not ok: break
    return ok, nodes[0], bad
