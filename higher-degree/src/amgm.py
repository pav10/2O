# Elements of T_l of nearly maximal norm (roadmap, Lemma 6.3).  Distinct nu, nu' in T_l satisfy
# prod_s |nu_s - nu'_s| >= |Delta|^{-1}.  If K of them have N(nu) >= theta (l/d)^d, then for every p > 0
#   -binom(K,2) log D + pK (log theta + d log(l/d)) - qKl <= d log M_K(p, q),
# where M_K(p, q) = max over K positive reals of prod_{a<b}|x_a - x_b| prod_a x_a^p e^{-q x_a}
#                 = q^{-binom(K,2) - pK} M_K(p, 1),
# and M_K(p, 1) is attained at half the zeros of the Laguerre polynomial L_K^{(2p-1)} (Stieltjes), whose
# discriminant, product and sum of zeros are explicit (Szego, (6.71.6)).  We take q = d((K-1)/2 + p)/l.
# A positive margin at some (K, p) shows that fewer than K such elements exist.  Margins are certified in mpmath.
import math
from mpmath import mp, mpf, log as mlog, loggamma, fsum
from scipy.optimize import minimize_scalar
mp.dps = 40
def _logM1(K, p, L=math.log, LG=math.lgamma, S=sum):
    a = 2 * p - 1
    vd = S((nu - 2 * K + 2) * L(nu) + (nu - 1) * L(nu + a) for nu in range(1, K + 1)) / 2 + (K - 1) * LG(K + 1)
    pr = S(L(a + j) for j in range(1, K + 1))
    return vd - (K * (K - 1) / 2) * L(2) + p * (pr - K * L(2)) - K * (K + a) / 2
def margin(K, p, d, l, logD, theta, exact=False):
    if exact:
        p, logD, theta = mpf(p), mpf(logD), mpf(theta)
        L, LG, S, K2 = mlog, loggamma, fsum, mpf(K * (K - 1)) / 2
    else:
        L, LG, S, K2 = math.log, math.lgamma, sum, K * (K - 1) / 2
    q = d * ((K - 1) / mpf(2) + p) / l if exact else d * ((K - 1) / 2 + p) / l
    lhs = -K2 * logD + p * K * (L(theta) + d * L(mpf(l) / d if exact else l / d)) - q * K * l
    return lhs - d * (-(K2 + p * K) * L(q) + _logM1(K, p, L, LG, S))
def best_p(K, d, l, logD, theta):
    r = minimize_scalar(lambda lp: -margin(K, math.exp(lp), d, l, logD, theta), bounds=(-8, 12),
                        method='bounded', options={'xatol': 1e-10})
    return math.exp(r.x), -r.fun
def kstar(d, l, logD, theta, Kmax=1 << 14):
    """Least K (found by doubling and bisection) with a certified positive margin, or None.
    Then fewer than K elements of T_l have N(nu) >= theta (l/d)^d, for every field with |Delta| <= e^logD."""
    ok = lambda K: best_p(K, d, l, logD, theta)[1] > 1e-6
    K = 2
    while K <= Kmax and not ok(K): K *= 2
    if K > Kmax: return None
    lo, hi = K // 2, K
    while hi - lo > 1:
        m = (lo + hi) // 2
        if ok(m): hi = m
        else: lo = m
    p, _ = best_p(hi, d, l, logD, theta)
    assert margin(hi, p, d, l, logD, theta, exact=True) > 0
    return hi
THETAS = [0.95, 0.9, 0.85, 0.8, 0.75, 0.7, 0.65, 0.6, 0.55, 0.5, 0.45, 0.4, 0.35, 0.3, 0.25, 0.2, 0.15, 0.1]
_cache = {}
def factor(d, l, logD, nS):
    """min over theta of theta + (1 - theta)(K - 1)/nS, a valid factor for sum_{nu in T_l} N(nu) / ((l/d)^d #T_l-bound)."""
    key = (d, l, round(logD, 9), nS)
    if key not in _cache:
        best = (1.0, None, None)
        for th in THETAS:
            K = kstar(d, l, logD, th)
            if K is None: break                      # smaller theta only makes it harder
            f = th + (1 - th) * (K - 1) / nS
            if f < best[0]: best = (f, th, K)
        _cache[key] = best
    return _cache[key]
