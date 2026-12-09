\\ gp -q etype_zeta.gp principal_census.gp siegel_T2.gp < /dev/null   (run from higher-degree/src)
\\ Degrees d with r_d = dim M_{2d} = 2 (d = 9, 10, 11, 13), principal codifferent delta*O, L = (O, Tr(delta x y)) = Z^k + L0, min L0 >= 2.
\\ Siegel's identity  (-1)^d |Delta|^{3/2} zeta_K(2)/(4 pi^2)^d = b_1 S_1 + b_2 S_2,  S_l = sum over nu in T_l of sigma(nu D),
\\ gives S_2 exactly (S_1 = d).  T_2 contains I_2 = delta*{w^t M w : Tr M = 2} (M half-integral psd; classical: M integral),
\\ and a universal Z-form forces T_2 = I_2 (Theorem 3.1(3)).  So S_2 > sum over I_2 of sigma excludes the field.
default(realprecision, 80); default(parisizemax, 2*10^9);
sigmaI(nf, a) = my(F = idealfactor(nf, a)); prod(k = 1, #F~, my(q = idealnorm(nf, F[k, 1]), e = F[k, 2]); (q^(e + 1) - 1) / (q - 1));
\\ a totally positive generator of O^vee, or 0 if there is none
posgen(bnf) =
{
  my(nf = bnf.nf, d = poldegree(nf.pol), e = bnfisprincipal(bnf, idealinv(nf, nf.diff)), g, sg, S, U, sol);
  if (e[1] != 0, return(0));
  g = e[2]; sg = nfeltsign(nf, g); S = bnfsignunit(bnf); S = matrix(#S~, #S, i, j, (1 - S[i, j]) / 2);   \\ columns: signs of the fundamental units as 0 (+) or 1 (-)
  my(t = Mod(vector(d, i, (1 - sg[i]) / 2)~, 2), A = Mod(concat(S, vector(d, i, 1)~), 2));   \\ last column: -1
  sol = iferr(matsolve(A, t), E, 0); if (sol == 0, return(0));
  my(u = nfeltpow(nf, -1, lift(sol[#sol])));
  for (k = 1, #sol - 1, u = nfeltmul(nf, u, nfeltpow(nf, bnf.fu[k], lift(sol[k]))));
  nfeltmul(nf, g, u);
}
T2test(P) =
{
  my(nf = nfinit(P), d = poldegree(P), D = abs(nf.disc), bnf = bnfinit(P, 1), del, G, mv, w, b, S2, I2all = Map(), I2cl = Map(), sa = 0, sc = 0);
  if (#siegelb(2 * d) != 2, return("r_d != 2"));
  if (bnf.no > 1 && bnfisprincipal(bnf, idealinv(nf, nf.diff), 0) != 0, return("non-principal codifferent"));
  del = posgen(bnf); if (del == 0, return("no totally positive generator (fails KY1 Cor. 4.5)"));
  G = matrix(d, d, i, j, nfelttrace(nf, nfeltmul(nf, del, nfeltmul(nf, nf.zk[i], nf.zk[j]))));
  if (abs(matdet(G)) != 1, return("bug: L not unimodular"));
  \\ L = Z^k + L0 with min L0 >= 2.  Under universality: T_1 = {delta w^2 : |w|^2 = 1} (S_1 = k), and
  \\ T_2 = I_2 = {2 w_i^2, w_i^2 + w_j^2 + c w_i w_j (c in {0,+-1}; classical c = 0), x^2 : |x|^2 = 2}.
  my(V1 = qfminim(G, 1)[3], V2 = qfminim(G, 2)[3], k = #V1, sq(a) = nfeltmul(nf, a, a));
  w = vector(k, i, V1[, i]);
  b = siegelb(2 * d);
  my(lhs = (-1)^d * D^(3/2) * lfun(lfuncreate(nf), 2) / (4 * Pi^2)^d);
  S2 = (lhs - b[1] * k) / b[2];
  for (i = 1, k, my(be = 2 * sq(w[i])); mapput(I2all, be, 1); mapput(I2cl, be, 1));
  for (i = 1, k, for (j = i + 1, k, for (c = -1, 1,
    my(be = sq(w[i]) + sq(w[j]) + c * nfeltmul(nf, w[i], w[j])); mapput(I2all, be, 1); if (c == 0, mapput(I2cl, be, 1)))));
  for (t = 1, #V2, if (qfeval(G, V2[, t]) == 2, my(be = sq(V2[, t])); mapput(I2all, be, 1); mapput(I2cl, be, 1)));
  foreach(Mat(I2all)[, 1], be, sa += sigmaI(nf, be));
  foreach(Mat(I2cl)[, 1], be, sc += sigmaI(nf, be));
  [Str("k=", k), S2, sa, sc, #I2all, #I2cl];
}
