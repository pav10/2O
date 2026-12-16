# Prime ideals of small norm and the units given by short vectors (roadmap, Lemma 6.12).  A prime ideal p of norm
# q = p^f gives the additive map phi: L -> O_K/p = F_p^f, z -> x_z mod p, which is onto and is nonzero on every z with
# x_z a unit, in particular on every z with |z|^2 <= m(K) + 1 (Lemma 8.2).  For each prime p we find the least f for
# which such a map (not necessarily onto) exists; then every prime ideal above p has residue degree at least that f.
# Search: phi is fixed by its values c_i in F_p^f \ {0} on short vectors b_1, ..., b_n that form a basis of L/pL; every
# other short vector z = sum a_i b_i (mod p) gives the condition sum a_i c_i != 0; depth-first search with pruning.
# Run from higher-degree/:  python3 src/prime_phi.py 20 3   (rank, norm bound m(K) + 1)
#                           -> results/etype/unimod/phi<rank>_<bound>.txt
import sys, re, ast, subprocess, itertools
import numpy as np
PRIMES = [2, 3, 5, 7, 11, 13]
def lattices(n):
    L, rs = [], None
    for line in open(f'results/etype/unimod/rank{n}.txt'):
        if line.startswith('[['): rs = line.strip()
        elif line.startswith('['): L.append((rs, line.strip()))
    return L
def short_vectors(gram, B):
    import tempfile, os
    code = f'default(parisizemax, 2000000000);\nG = {gram};\nV = qfminim(G, {B})[3];\nfor (j = 1, #V, print(V[, j]~));\nquit;\n'
    with tempfile.NamedTemporaryFile('w', suffix='.gp', delete=False) as fh: fh.write(code)
    out = subprocess.run(['gp', '-q', fh.name], capture_output=True, text=True, stdin=subprocess.DEVNULL).stdout
    os.unlink(fh.name)
    return [ast.literal_eval(l) for l in out.split('\n') if l.startswith('[')]
def rank_mod(M, p):
    M = M.copy() % p; r = 0; rows, cols = M.shape
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i, c]), None)
        if piv is None: continue
        M[[r, piv]] = M[[piv, r]]; M[r] = (M[r] * pow(int(M[r, c]), -1, p)) % p
        for i in range(rows):
            if i != r and M[i, c]: M[i] = (M[i] - M[i, c] * M[r]) % p
        r += 1
    return r
def solve_coords(Bm, Z, p):
    """coordinates of the rows of Z in the basis rows of Bm, mod p"""
    n = Bm.shape[0]; A = np.concatenate([Bm.T % p, np.eye(n, dtype=np.int64)], axis=1)
    # invert Bm^T mod p by Gauss-Jordan
    M = A.copy(); r = 0
    for c in range(n):
        piv = next(i for i in range(r, n) if M[i, c] % p)
        M[[r, piv]] = M[[piv, r]]; M[r] = (M[r] * pow(int(M[r, c]), -1, p)) % p
        for i in range(n):
            if i != r and M[i, c]: M[i] = (M[i] - M[i, c] * M[r]) % p
        r += 1
    inv = M[:, n:]                       # inverse of Bm^T
    return (Z @ inv.T) % p              # z = a Bm  <=>  a = z (Bm^T)^{-1}^T ... rows: a^T = inv z^T
def basis_order(Z, p, n):
    """greedy: choose short vectors b_1, b_2, ... independent mod p, each time the one whose residue modulo the span so
    far is shared (up to scalars) by the most short vectors, so that many conditions are checked early."""
    R = Z % p; chosen = []; ech = []
    for _ in range(n):
        nz = R.any(axis=1)
        idx = np.nonzero(nz)[0]
        # canonical form: scale so that the first nonzero entry is 1
        first = np.argmax(R[idx] != 0, axis=1)
        lead = R[idx, first]
        inv = np.array([pow(int(x), -1, p) for x in range(1, p)])
        Rn = (R[idx] * inv[lead - 1][:, None]) % p
        keys = {}
        for t, row in zip(idx, map(bytes, Rn.astype(np.int8))):
            keys.setdefault(row, []).append(t)
        if not keys: break                       # the short vectors span a proper subspace of L/pL
        best = max(keys.values(), key=len)
        i = best[0]; chosen.append(int(i))
        e = R[i].copy(); c = int(np.argmax(e != 0)); e = (e * pow(int(e[c]), -1, p)) % p
        R = (R - np.outer(R[:, c], e)) % p
    return chosen
def exists(Z, p, f, n, order=None, cap=2 * 10 ** 6):
    """Is there phi: L -> F_p^f, nonzero on all rows of Z?  Values encoded as integers 0..p^f-1 (base-p digits)."""
    q = p ** f
    digits = np.array([[(x // p ** e) % p for e in range(f)] for x in range(q)])
    enc = lambda v: int(sum(int(v[e]) * p ** e for e in range(f)))
    add = [[enc((digits[x] + digits[y]) % p) for y in range(q)] for x in range(q)]
    mul = [[enc((a * digits[x]) % p) for x in range(q)] for a in range(p)]
    m = len(order); Bm = Z[order] % p
    for e in np.eye(n, dtype=np.int64):    # complete to a basis of L/pL; short vectors have no component there
        if Bm.shape[0] < n and rank_mod(np.vstack([Bm, e]), p) > Bm.shape[0]: Bm = np.vstack([Bm, e])
    A = solve_coords(Bm, Z, p)            # A[t] = coefficients of z_t
    assert not A[:, m:].any()
    A = A[:, :m]; n = m
    # conditions grouped by their last nonzero coordinate
    last = [max(np.nonzero(a)[0]) if a.any() else -1 for a in A]
    by = [[] for _ in range(n)]
    for t, a in enumerate(A):
        if last[t] >= 0:
            sup = [(int(i), int(a[i])) for i in np.nonzero(a)[0]]
            by[last[t]].append(sup)
    for j in range(n):                    # deduplicate
        by[j] = [list(s) for s in {tuple(s) for s in by[j]}]
    c = [0] * n
    sys.setrecursionlimit(10000)
    nodes = [0]
    def rec(j):
        if j == n: return True
        for v in range(1, q):
            c[j] = v; nodes[0] += 1
            if nodes[0] > cap: raise TimeoutError
            ok = True
            for sup in by[j]:
                s = 0
                for i, a in sup: s = add[s][mul[a][c[i]]]
                if s == 0: ok = False; break
            # (conditions are sorted so that those failing most often come first)
            if ok and rec(j + 1): return True
        return False
    try: r = rec(0)
    except TimeoutError: r = None        # undecided: treated as possible
    return r, nodes[0]
def fmin(Z, p, n, fmax=6):
    order = basis_order(Z, p, n)
    for f in range(1, fmax + 1):
        if p ** f > 64: return f, 0              # large enough; not needed
        r, nodes = exists(Z, p, f, n, order)
        if r is not False: return f, nodes       # a map exists, or the search was inconclusive
    return fmax + 1, 0
if __name__ == '__main__':
    n, B = int(sys.argv[1]), int(sys.argv[2])
    out = open(f'results/etype/unimod/phi{n}_{B}.txt', 'w')
    out.write(f"# rank {n}: least residue degree f(p) of a prime ideal above p, from additive maps nonzero on the vectors of norm <= {B}\n")
    for rs, gram in lattices(n):
        Z = np.array(short_vectors(gram, B), dtype=np.int64)
        res = []
        for p in PRIMES:
            f, nodes = fmin(Z, p, n)
            res.append(f'{p}:{f}')
            if f is not None and p ** f >= 32: pass
        line = f"{rs}  #short={len(Z)}  " + ' '.join(res)
        print(line, flush=True); out.write(line + '\n')

def min_collisions(Z, roots, p, f, n, cap=2 * 10 ** 6):
    """Least number of pairs of roots {a, b} (classes up to sign) with phi(a) = +-phi(b), over all additive maps
    phi: L -> F_p^f that are nonzero on the rows of Z (roots among them); None if there is no such map or the
    enumeration exceeds the cap (then the balanced count must be used).  Used in Lemma 6.13."""
    q = p ** f
    order = basis_order(Z, p, n)
    digits = np.array([[(x // p ** e) % p for e in range(f)] for x in range(q)])
    enc = lambda v: int(sum(int(v[e]) * p ** e for e in range(f)))
    add = [[enc((digits[x] + digits[y]) % p) for y in range(q)] for x in range(q)]
    mul = [[enc((a * digits[x]) % p) for x in range(q)] for a in range(p)]
    neg = [mul[p - 1][x] for x in range(q)]
    m = len(order); Bm = Z[order] % p
    for e in np.eye(n, dtype=np.int64):
        if Bm.shape[0] < n and rank_mod(np.vstack([Bm, e]), p) > Bm.shape[0]: Bm = np.vstack([Bm, e])
    A = solve_coords(Bm, Z, p)[:, :m]; Ar = solve_coords(Bm, roots, p)[:, :m]
    last = [max(np.nonzero(a)[0]) if a.any() else -1 for a in A]
    by = [[] for _ in range(m)]
    for t, a in enumerate(A):
        if last[t] >= 0: by[last[t]].append([(int(i), int(a[i])) for i in np.nonzero(a)[0]])
    for j in range(m): by[j] = [list(s) for s in {tuple(s) for s in by[j]}]
    rs = [[(int(i), int(a[i])) for i in np.nonzero(a)[0]] for a in Ar]
    c = [0] * m; best = [None]; cnt = [0]
    def val(sup):
        s = 0
        for i, a in sup: s = add[s][mul[a][c[i]]]
        return s
    def rec(j):
        if j == m:
            cnt[0] += 1
            if cnt[0] > cap: raise TimeoutError
            vals = [min(val(r), neg[val(r)]) for r in rs]
            from collections import Counter
            col = sum(math.comb(v, 2) for v in Counter(vals).values())
            if best[0] is None or col < best[0]: best[0] = col
            return
        for v in range(1, q):
            c[j] = v
            if all(val(sup) for sup in by[j]): rec(j + 1)
    import math
    try: rec(0)
    except TimeoutError: return None, cnt[0]
    return best[0], cnt[0]
