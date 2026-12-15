\\ nK.gp -- the invariant n(K) of Theorem 8.8 of notes/roadmap-d43.pdf.
\\ n(K) is the least positive integer n such that nO_K has an integral divisor g with g^2 D principal
\\ (D the different).  By Hecke such g exist; n(K) = 1 iff the codifferent is principal.
\\ Run from higher-degree/src:  gp -q nonprincipal_check.gp nK.gp < /dev/null
default(parisizemax, 4*10^9);

\\ the classes c with 2c = t in the class group with cycle structure cyc (discrete logs)
halves(t, cyc) =
{
  my(S = [[]]);
  for (i = 1, #cyc, my(ci = cyc[i], ti = t[i] % ci, opts = List());
    for (x = 0, ci - 1, if ((2*x - ti) % ci == 0, listput(opts, x)));
    S = concat(vector(#S, k, vector(#opts, j, concat(S[k], [opts[j]])))));
  S;
}

\\ [n, N(g), g's prime factorisation as [p, f, e, exponent]] for the least n <= NMAX, or 0
nK(bnf, NMAX = 200) =
{
  my(nf = bnf.nf, cyc = bnf.cyc, t, H);
  t = bnfisprincipal(bnf, idealinv(nf, nf.diff), 0);
  H = Set(halves(t, cyc));
  if (setsearch(H, vector(#cyc)), return([1, 1, []]));
  for (n = 2, NMAX,
    my(F = idealfactor(nf, n), P = F[,1], E = F[,2], C = vector(#P, i, bnfisprincipal(bnf, P[i], 0)));
    forvec(a = vector(#P, i, [0, E[i]]),
      my(c = vector(#cyc, k, sum(i = 1, #P, a[i] * C[i][k]) % cyc[k]));
      if (setsearch(H, c),
        return([n, idealnorm(nf, idealfactorback(nf, P, a~)),
                vector(#P, i, [P[i].p, P[i].f, P[i].e, a[i]])]))));
  0;
}

\\ does the integral ideal I have an integral divisor in one of the classes H?
hasdiv(bnf, I, H) =
{
  my(nf = bnf.nf, F = idealfactor(nf, I), P = F[,1], E = F[,2], C, cyc = bnf.cyc);
  if (setsearch(H, vector(#cyc)), return(1));
  C = vector(#P, i, bnfisprincipal(bnf, P[i], 0));
  forvec(a = vector(#P, i, [0, E[i]]),
    if (setsearch(H, vector(#cyc, k, sum(i = 1, #P, a[i] * C[i][k]) % cyc[k])), return(1)));
  0;
}

\\ eta(K) = least max_j sigma_j(g)^2 over nonzero g in O_K such that gO_K has an integral divisor g' with
\\ g'^2 D principal, searched over T_2(g) <= B.  Returns [eta, g, minpoly] or 0; eta <= n(K)^2.
etaK(bnf, B) =
{
  my(nf = bnf.nf, d = poldegree(nf.pol), t, H, T, U, S, best = 0);
  t = bnfisprincipal(bnf, idealinv(nf, nf.diff), 0);
  H = Set(halves(t, bnf.cyc));
  if (setsearch(H, vector(#bnf.cyc)), return([1, 1, x - 1]));
  T = round(real(nf[5][1]~ * nf[5][1]));
  U = qflllgram(T); T = U~ * T * U;
  S = qfminim(T, B, , 2)[3];
  for (k = 1, #S, my(c = U * S[,k], g = nfbasistoalg(nf, c), e = nfeltembed(nf, c), h);
    h = vecmax(apply(z -> z^2, e));
    if (best && h >= best[1], next);
    if (hasdiv(bnf, idealhnf(nf, c), H), best = [h, lift(g), minpoly(g)]));
  best;
}

\\ an integral divisor of the ideal I lying in one of the classes H (as an ideal), or 0
getdiv(bnf, I, H) =
{
  my(nf = bnf.nf, F = idealfactor(nf, I), P = F[,1], E = F[,2], C, cyc = bnf.cyc);
  C = vector(#P, i, bnfisprincipal(bnf, P[i], 0));
  forvec(a = vector(#P, i, [0, E[i]]),
    if (setsearch(H, vector(#cyc, k, sum(i = 1, #P, a[i] * C[i][k]) % cyc[k])),
      return(idealfactorback(nf, P, a~))));
  0;
}

\\ the lattice (g, Tr(lambda xy)), lambda = 1/kappa, kappa >> 0 generating g^2 D, for the ideal g dividing gO_K
\\ (g as found by etaK).  Returns [det, number of norm-1 vectors, minimum, N(g)].
glattice(bnf, gel) =
{
  my(nf = bnf.nf, d = poldegree(nf.pol), t, H, G, J, kap, s, B, M, Gr);
  t = bnfisprincipal(bnf, idealinv(nf, nf.diff), 0); H = Set(halves(t, bnf.cyc));
  G = getdiv(bnf, idealhnf(nf, gel), H);
  J = idealmul(nf, idealpow(nf, G, 2), nf.diff);
  kap = bnfisprincipal(bnf, J, 1)[2];                         \\ a generator of g^2 D
  s = nfeltsign(nf, kap);                                      \\ make it totally positive with a unit of the same signature
  my(U = concat([-1], bnf.fu), SG = matrix(d, #U, i, j, (1 - nfeltsign(nf, U[j])[i]) / 2), w);
  w = matsolve(Mod(SG, 2), Mod(vector(d, i, (1 - s[i]) / 2)~, 2));
  kap = nfeltmul(nf, kap, nffactorback(nf, U, lift(w)));
  if (vecmin(nfeltsign(nf, kap)) < 0, error("glattice: sign"));
  B = idealhnf(nf, G);                                         \\ Z-basis of g (columns, in nf.zk coordinates)
  M = nf[5][1]; my(kv = nfeltembed(nf, kap));
  Gr = matrix(d, d, i, j, sum(k = 1, d, (M * B[,i])[k] * (M * B[,j])[k] / kv[k]));
  Gr = round(real(Gr) * 10^6) / 10^6;
  [matdet(Gr), #qfminim(round(Gr), 1)[3] * 2, qfminim(round(Gr), , 1)[1], idealnorm(nf, G)];
}
