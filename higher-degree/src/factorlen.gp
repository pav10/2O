\\ factorlen.gp -- factorisation length of rational primes in O_K and the test of Corollary 8.3 of
\\ notes/roadmap-d43.pdf.  Run from higher-degree/src:  gp -q factorlen.gp < /dev/null
\\
\\ If K (degree d <= 43) admits a universal Z-form, then by [KY1, Lemma 4.6] a product of j non-units
\\ gamma = a_1...a_j in O_K^+ satisfies Tr(delta*gamma) >= mu(delta) + j for every totally positive
\\ delta in the codifferent.  For gamma = p and delta in T_{m(K)} this gives j_p <= (p-1) m(K) <= (p-1) r_d,
\\ where j_p is the largest number of non-unit factors of p in O_K.  (Units of every signature let us
\\ take the factors totally positive.)  j_p is the largest number of blocks in a partition of the
\\ multiset of prime ideals above p (with multiplicity) into blocks whose product is principal.
default(parisizemax, 2*10^9);

rd(d) = my(k = 2*d); k \ 12 + (k % 12 != 2);          \\ dim M_k(SL_2 Z) for even k >= 4

\\ largest number of blocks: brute force over the multiset (small)
blocks(cls, cyc) =
{
  my(n = #cls, best = 0, zero = vector(#cyc));
  if (n == 0, return(0));
  \\ recursive: choose a block containing element 1, with principal product, maximise 1 + blocks(rest)
  forsubset(n - 1, S0,
    my(S = concat([1], apply(t -> t + 1, Vec(S0))), c = sum(i = 1, #S, cls[S[i]]), ok = 1);
    for (t = 1, #cyc, if (c[t] % cyc[t], ok = 0; break));
    if (!ok, next);
    my(rest = List()); for (i = 2, n, if (!setsearch(Set(S), i), listput(rest, cls[i])));
    my(b = blocks(Vec(rest), cyc));
    if (b >= 0, best = max(best, 1 + b)));
  if (best == 0, -1, best);   \\ -1: no partition into principal blocks (cannot happen for p O_K itself)
}

factorlen(bnf, p) =
{
  my(F = idealprimedec(bnf, p), cls = List());
  for (i = 1, #F, my(c = bnfisprincipal(bnf, F[i], 0)); for (k = 1, F[i].e, listput(cls, c)));
  blocks(Vec(cls), bnf.cyc);
}

\\ census over totally real abelian fields: degree 2..DMAX, conductor <= N (abelian() from principal_census.gp)
\\ output per field: conductor, degree, r_d, class group, F_2-rank of unit signatures, j_2, j_3, verdict
flcensus(N, DMAX, F) =
{
  my(L = abelian(N, DMAX), cnt = Map());
  L = vecsort(L, (a, b) -> cmp([poldegree(a[2]), a[1]], [poldegree(b[2]), b[1]]));
  for (i = 1, #L,
    my(n = L[i][1], P = L[i][2], d = poldegree(P), r = rd(d), b, s, j2, j3, v);
    b = iferr(alarm(600, bnfinit(P, 1)), E, 0);
    if (b === 0, write(F, [n, d, P, "bnfinit timeout"]); next);
    s = unitsigns(b); j2 = factorlen(b, 2); j3 = factorlen(b, 3);
    v = strjoin(select(t -> t != "", [if (s < d, "signs", ""), if (j2 > r, "j2>r_d", ""), if (j3 > 2*r, "j3>2r_d", "")]), " ");
    if (v == "", v = if (j2 >= 2, Str("survives (m(K)>=", j2, ")"), "survives"));
    write(F, [n, d, r, P, b.cyc, Str(s, "/", d), j2, j3, v]));
}
