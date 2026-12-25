# Unconditional lower bound for the discriminant of a totally real field of degree n with prescribed prime ideals of
# small norm: Weil's explicit formula for zeta_K (Poitou, Odlyzko) with F(x) = f(x/c)/cosh(x/2), where
# f(x) = (1-|x|) cos(pi x) + sin(pi |x|)/pi on |x| <= 1 (f >= 0, f^ >= 0, f(0) = 1).  The zeros contribute >= 0 since
# cosh(a x)/cosh(x/2) is positive definite for |a| <= 1/2, and the prime ideals contribute >= 0 since F >= 0:
#   log|Delta| >= n (gamma + log 8 pi + pi/2) - n int_0^oo (1 - F)(1/(2 sinh(x/2)) + 1/(2 cosh(x/2))) dx
#                 - 4 int_0^oo F cosh(x/2) dx + 2 sum_{p, m >= 1} log Np Np^(-m/2) F(m log Np).
# Here 4 int_0^oo F cosh(x/2) = 16 c / pi^2.  Run from higher-degree/:  python3 src/poitou.py  (checks on known fields)
import math
from mpmath import mp, mpf, quad, cos, sin, cosh, sinh, pi, euler, log
mp.dps = 30
def f(x):
    x = abs(x)
    return (1 - x) * cos(pi * x) + sin(pi * x) / pi if x < 1 else mpf(0)
def F(x, c): return f(mpf(x) / c) / cosh(mpf(x) / 2)
_A = {}
def arch(c):
    """gamma + log 8 pi + pi/2 - int_0^oo (1 - F)(1/(2 sinh) + 1/(2 cosh)), per unit degree"""
    if c not in _A:
        k = lambda x: 1 / (2 * sinh(x / 2)) + 1 / (2 * cosh(x / 2))
        I = quad(lambda x: (1 - F(x, c)) * k(x), [0, c / 4, c / 2, c]) + quad(lambda x: k(x), [c, mp.inf])
        _A[c] = euler + log(8 * pi) + pi / 2 - I
    return _A[c]
_P = {}
def pgain(q, c, mmax=60):
    """2 sum_m log q q^(-m/2) F(m log q): what one prime ideal of norm q adds to log|Delta|"""
    if (q, c) in _P: return _P[(q, c)]
    s = mpf(0)
    for m in range(1, mmax):
        if m * math.log(q) >= c: break
        s += mpf(q) ** (-mpf(m) / 2) * F(m * log(q), c)
    _P[(q, c)] = 2 * log(q) * s
    return _P[(q, c)]
def logdisc_lower(n, primes, c):
    """primes: {q: number of prime ideals of norm q}"""
    return n * arch(c) - 16 * mpf(c) / pi ** 2 + sum(k * pgain(q, c) for q, k in primes.items())
def rd_lower(n, primes, cs=None):
    cs = cs or [mpf(x) / 4 for x in range(4, 60)]
    return max(math.exp(float(logdisc_lower(n, primes, c)) / n) for c in cs)
if __name__ == '__main__':
    for n in (2, 3, 6, 8, 10, 24):
        print(n, 'no primes:', round(rd_lower(n, {}), 4))
