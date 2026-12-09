\\ gp -q src/cyclotomic_check.gp < /dev/null > results/etype/cyclotomic.txt   (run from higher-degree/)
\\ K = Q(zeta_p)^+, omega = zeta_p + zeta_p^-1, alpha = 2 - omega, delta = alpha/p.
\\ (a) for primes 5 <= p <= 103: delta >> 0, the lattice (O_K, Tr(delta x y)) is unimodular with 2d vectors of norm 1
\\     (so it is Z^d), and Tr(delta alpha) = 3;
\\ (b) for 7 <= p <= 23: whether 2 alpha is a sum of squares in O_K (exhaustive search: every square x^2 with
\\     x^2 << 2 alpha has Tr(x^2) <= Tr(2 alpha); qfminim on the trace form lists all such x).
default(realprecision, 60); default(parisizemax, 2*10^9);
emb(z) = real(conjvec(z));
sosrec(cand, r, start) =
{
  if (r == 0, return(1));
  my(er = emb(r));
  for (i = start, #cand, if (vecmin(er - emb(cand[i])) >= -1e-30, if (sosrec(cand, r - cand[i], i), return(1))));
  0;
}
sos(f, zk, beta) =
{
  my(d = poldegree(f), T = matrix(d, d, i, j, trace(zk[i] * zk[j])), V = qfminim(T, trace(beta), , 2)[3], cand = List(), eb = emb(beta));
  for (i = 1, #V, my(xx = (zk * V[, i])^2); if (vecmin(eb - emb(xx)) >= -1e-30, listput(cand, xx)));
  sosrec(Vec(cand), beta, 1);
}
{
  print("# p d delta>>0 det(L) #norm-1-vectors Tr(delta*alpha) 2alpha_is_sum_of_squares");
  forprime(p = 5, 103,
    my(d = (p - 1) / 2, f = polsubcyclo(p, d), zk, w, del, G, s = "-");
    zk = vector(d, i, Mod(nfbasis(f)[i], f)); w = Mod(x, f); del = (2 - w) / p;
    G = matrix(d, d, i, j, trace(del * zk[i] * zk[j]));
    if (p >= 7 && p <= 23, s = sos(f, zk, 2 * (2 - w)));
    printf("%3d %2d %d %s %d %s %s\n", p, d, vecmin(emb(del)) > 0, matdet(G), qfminim(G, 1, , 2)[1], trace(del * (2 - w)), s));
}
