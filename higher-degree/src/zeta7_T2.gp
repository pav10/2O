\\ The layer T_2 of Q(sqrt5) and Q(zeta_7+zeta_7^-1): which elements are delta_0 w^t M w with M integral (classical)
\\ or half-integral, for an orthonormal basis w of (O_K, Tr(delta_0 xy)).  Run: gp -q src/zeta7_T2.gp < /dev/null
default(realprecision, 50);
chk(pol) = {
  my(K = bnfinit(pol, 1), nf = K.nf, d = poldegree(pol), g, U, best = 0, de, M, dv, G, Uc, W, Q2, sol, T, img, all, P);
  g = bnfisprincipal(K, idealinv(nf, nf.diff), 1)[2];
  U = concat([-1], K.fu);
  forvec(e = vector(#U, i, [-6, 6]),
    my(t = nfeltmul(nf, g, nffactorback(nf, U, e~)));
    if (vecmin(nfeltsign(nf, t)) > 0,
      my(tr = nfelttrace(nf, t));
      if (!best || tr < best[1], best = [tr, t])));
  print("degree ", d, ", Tr delta0 = ", best[1]); de = best[2];
  M = nf[5][1]; dv = nfeltembed(nf, de);
  G = round(real(matrix(d, d, i, j, sum(s = 1, d, M[s, i] * M[s, j] * dv[s]))));
  Uc = qflllgram(G); print("reduced Gram = identity: ", Uc~ * G * Uc == matid(d));
  W = vector(d, j, Uc[,j]);
  Q2 = real(matrix(d, d, i, j, sum(s = 1, d, M[s, i] * M[s, j] * dv[s]^2)));
  sol = qfminim(Q2, 4 + 1e-9, , 2)[3]; T = List();
  for (k = 1, #sol,
    foreach([1, -1], sg,
      my(b = sg * sol[,k], e = nfeltembed(nf, nfeltmul(nf, de, b)));
      if (vecmin(e) > 1e-30 && abs(vecsum(e) - 2) < 1e-20, listput(T, b))));
  T = Set(T); print("#T_2 = ", #T);
  img = List(); all = List(); P = matrix(d, d, i, j, nfalgtobasis(nf, nfeltmul(nf, W[i], W[j])));
  for (i = 1, d, listput(img, 2 * P[i,i]); listput(all, 2 * P[i,i]));
  for (i = 1, d,
    for (j = i + 1, d,
      for (m2 = -2, 2,
        my(b = P[i,i] + P[j,j] + m2 * P[i,j]);
        listput(all, b);
        if (m2 % 2 == 0, listput(img, b)))));
  img = Set(img); all = Set(all);
  print("T_2 in the classical image: ", #setintersect(T, img), " of ", #T, "; in the half-integral image: ", #setintersect(T, all))
}

chk(x^2 - x - 1);
chk(x^3 + x^2 - 2*x - 1);
