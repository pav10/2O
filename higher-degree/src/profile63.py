# Lemma 6.3 as a bound on sums of logarithms.  For K elements nu_a of T_l whose pairwise differences have
# |N| >= e^{-logD}, the inequality of src/amgm.py with sum_a log t_a in place of K log theta gives
#   sum_a log t_a <= B(K) = min_p -margin(K, p, d, l, logD, theta=1)/p,   t_a = N(nu_a)/(l/d)^d <= 1.
# If y_1 >= y_2 >= ... are the increments of the least concave majorant of K -> min(B(K), 0) (K >= 0, value 0
# at 0), every such family, sorted, is weakly submajorized by y, so sum_a t_a <= sum_{a <= m} e^{y_a} for m elements
# (Karamata, x -> e^x increasing and convex).
import math
from scipy.optimize import minimize_scalar
import amgm
def B(K, d, l, logD, gain=0.0):
    """certified: the minimizing p is found in floating point, the bound -margin/p is evaluated in mpmath.
    gain: a lower bound for log prod_{a<b} |N(nu_a - nu_b)| + C(K,2) logD beyond the separation e^{-logD}
    (generalized factorials, see coset_profile)."""
    if K == 1: return 0.0
    r = minimize_scalar(lambda lp: -(amgm.margin(K, math.exp(lp), d, l, logD, 1.0) + gain) / math.exp(lp),
                        bounds=(-8, 12), method='bounded', options={'xatol': 1e-10})
    p = math.exp(r.x)
    val = -(amgm.margin(K, p, d, l, logD, 1.0, exact=True) + amgm.mpf(gain)) / amgm.mpf(p)
    return min(0.0, float(val) + 1e-9)
def majorant(vals):
    """vals[K] for K = 0..m with vals[0] = 0; returns increments of the least concave majorant (decreasing)."""
    hull = [(0, 0.0)]
    for K in range(1, len(vals)):
        hull.append((K, vals[K]))
        while len(hull) >= 3:
            (x0, y0), (x1, y1), (x2, y2) = hull[-3:]
            if (y1 - y0) * (x2 - x1) <= (y2 - y1) * (x1 - x0): hull.pop(-2)   # middle point not above chord
            else: break
    inc = []
    for (x0, y0), (x1, y1) in zip(hull, hull[1:]):
        inc += [(y1 - y0) / (x1 - x0)] * (x1 - x0)
    return inc
def S(m, d, l, logD):
    """upper bound for the sum of t over m elements with separation e^{-logD}"""
    vals = [0.0] + [B(K, d, l, logD) for K in range(1, m + 1)]
    return sum(math.exp(y) for y in majorant(vals)) * (1 + 1e-9)
def W(q, K):
    """exponent of a prime of norm q in 0! 1! ... (K-1)! of O (Bhargava): sum_{i<K} sum_{e>=1} floor(i/q^e)"""
    s, Q = 0, q
    while Q < K:
        n, r = divmod(K, Q); s += Q * n * (n - 1) // 2 + n * r; Q *= q
    return s
def coset_total(N, G, d, l, logD, M, gainf=None, want_y=False):
    """Upper bound for the sum of t over N elements lying in at most G classes, two elements of one class having
    separation e^{-logD}.  Inside a class with k elements, sorted t_1 >= t_2 >= ...: the first min(k, M) are weakly
    submajorized by the hull increments y_1 >= ... >= y_M, and every later one has log t <= ybar = (y_1+...+y_M)/M
    (sorting).  So the class contributes at most F(k), F(k) = sum_{a <= min(k,M)} e^{y_a} + max(0, k - M) e^{ybar}.
    With Fhat the least concave majorant of F (Fhat(0) = 0), Jensen over the G classes gives G Fhat(N/G)."""
    vals = [0.0] + [B(K, d, l, logD, gainf(K) if gainf else 0.0) for K in range(1, M + 1)]
    y = majorant(vals); ybar = sum(y) / M
    pts, acc = [(0.0, 0.0)], 0.0
    for a, ya in enumerate(y, 1):
        acc += math.exp(ya); pts.append((float(a), acc))
    big = 1e18; pts.append((big, acc + (big - M) * math.exp(ybar)))
    hull = []
    for p_ in pts:                                     # upper concave hull
        while len(hull) >= 2:
            (x0, y0), (x1, y1) = hull[-2], hull[-1]
            if (y1 - y0) * (p_[0] - x1) <= (p_[1] - y1) * (x1 - x0): hull.pop()
            else: break
        hull.append(p_)
    x = N / G
    for (x0, y0), (x1, y1) in zip(hull, hull[1:]):
        if x0 <= x <= x1:
            tot = G * (y0 + (y1 - y0) * (x - x0) / (x1 - x0)) * (1 + 1e-9)
            return (tot, y) if want_y else tot
    raise ValueError
