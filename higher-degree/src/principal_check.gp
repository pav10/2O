\\ gp -q etype_zeta.gp principal_check.gp < /dev/null : Theorem 3.1 and Corollary 3.3 of notes/roadmap-d43.tex on the fields satisfying (1.1)
\\ principal codifferent: L = (O, Tr(delta0 x y)) is unimodular; compare #T_1 with kiss(L)/2 and the exact identity
chk(P) =
{
  my(bnf = bnfinit(P, 1), nf = bnf.nf, d = poldegree(P), D = abs(nf.disc), T = traceL(nf, 1), zk = nf.zk, de = T[1], G, mv, nunit = 0, A, Z);
  G = matrix(d, d, i, j, nfelttrace(nf, nfeltmul(nf, de, nfeltmul(nf, zk[i], zk[j]))));
  mv = qfminim(G, 1, , 2);
  for (k = 1, #mv[3], if (abs(nfeltnorm(nf, mv[3][, k])) == 1, nunit++));
  A = (2*d - 1)! * zeta(2*d);
  Z = Mat(partialzeta2(bnf));
  printf("%s disc=%d  det G=%d  min G=%d  #norm-1 pairs=%d (units: %d)  #T_1=%d  |D|^{3/2} zeta(2;[O]) / A_d = %.6f\n",
    P, D, matdet(G), qfminim(G, , 1, 2)[2], mv[1] / 2, nunit, #T, D^(3/2) * Z[1, 2] / A);
}

foreach([x^2 - x - 1, x^3 - x^2 - 2*x + 1, x^4 - x^3 - 3*x^2 + x + 1, x^4 - x^3 - 4*x^2 + 4*x + 1, x^5 - x^4 - 4*x^3 + 3*x^2 + 3*x - 1], P, chk(P));
