# Residue classes mod 2 in S_l(Z^d) for all forms (roadmap, Lemma 6.25).  Reads the tallies of src/psdclass.c
# (results/etype/psd_classes/cls{l}.txt) and combines Lemma 6.3 within classes (separation 2^d/|Delta|) with Lemma 6.3
# on the whole layer (separation 1/|Delta|).
import sys, math
sys.path.insert(0, 'src')
from math import comb
from fractions import Fraction as Fr
import amgm
CLSDIR = 'results/etype/psd_classes/cls{}.txt'
_types = {}
def types(l):
    """{(s, vbits, ebits): {t: A}} with A the number of matrices on s + t coordinates whose odd pattern is the given
    labelled pattern on the first s coordinates (A = tally / binom(k, s), checked to be integral)"""
    if l not in _types:
        T = {}
        for line in open(CLSDIR.format(l)):
            k, s, t, vb, eb, c = map(int, line.split())
            q, r = divmod(c, comb(k, s)); assert r == 0, (l, line)
            T.setdefault((s, vb, eb), {})[t] = T.setdefault((s, vb, eb), {}).get(t, 0) + q
        _types[l] = T
    return _types[l]
def distribution(d, l):
    """{n: number of classes of size n} for S_l(Z^d)"""
    out = {}
    for (s, vb, eb), A in types(l).items():
        if s > d: continue
        n = sum(comb(d - s, t) * a for t, a in A.items())
        out[n] = out.get(n, 0) + comb(d, s)
    return out
def check(d, l, counts):
    dist = distribution(d, l); tot = sum(n * m for n, m in dist.items())
    assert tot == sum(comb(d, k) * counts[k] for k in counts), (d, l)
    return tot
_kc = {}
def kst(d, l, logD, th):
    key = (d, l, round(logD, 9), th)
    if key not in _kc: _kc[key] = amgm.kstar(d, l, logD, th)
    return _kc[key]
def factor(d, l, logD, N, dist=None, thetas=None):
    """upper bound for (sum of N(nu)/(l/d)^d over the N elements of T_l)/N, for |Delta| <= e^logD, using the cap
    min(global Lemma 6.3, sum over classes of min(n_c, class Lemma 6.3)) on the number of elements above each theta"""
    thetas = thetas or amgm.THETAS
    dist = distribution(d, l) if dist is None else dist
    caps = []
    for th in thetas:
        kg = kst(d, l, logD, th); kc = kst(d, l, logD - d * math.log(2), th)
        c = N if kg is None else min(N, kg - 1)
        if kc is not None:
            c = min(c, sum(m * min(n, kc - 1) for n, m in dist.items()))
            c = min(c, 2 ** (d - 1) * (kc - 1))   # T_l lies in the 2^(d-1) cosets of 2 O^vee with trace = l mod 2
        caps.append(c)
    for j in range(len(caps) - 2, -1, -1): caps[j] = min(caps[j], caps[j + 1])
    tot, used, prev = 0, 0, 1.0
    for th, c in zip(thetas, caps):
        c = min(c, N); tot += (c - used) * prev; used = c; prev = th
    tot += (N - used) * prev
    return min(1.0, tot / N)
