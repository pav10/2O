\\ selfmin_box.gp -- codifferent points of trace mu in the central box |d y_j/mu - 1| <= 1/9 (Proposition 8.5 of
\\ notes/roadmap-d43.pdf), compared with vol/covol, and how many of them are self-minimal.
\\ Run from higher-degree/src:  gp -q selfmin_box.gp < /dev/null
default(parisizemax, 4*10^9);
boxcount(P, mu) =
{
  my(nf = nfinit(P), d = poldegree(P), D = abs(nf.disc), Z = nf.zk, T, Bd, M, G, S, c = mu/d, rr, cnt = 0, smin = 0, pts = List());
  T = round(real(nf[5][1]~ * nf[5][1]));   \\ trace form on O (totally real)
  Bd = T^-1;                                                       \\ columns: dual basis in O coordinates
  M = nf[5][1];                                                        \\ embeddings of zk (real, d x d)
  G = real(Bd~ * M~ * M * Bd);                                     \\ T2 Gram of O^vee in dual coords
  rr = mu^2/d + d*(c/9)^2;
  S = qfminim(G, rr * (1 + 1e-12), , 2)[3];
  for (k = 1, #S, my(v = S[,k]);
    foreach([v, -v], w,
      my(y = M * (Bd * w), tr = round(vecsum(y)));
      if (tr != mu, next);
      if (vecmax(apply(t -> abs(d*t/mu - 1), y~)) > 1/9, next);
      cnt++; listput(pts, [Bd*w, y])));
  \\ self-minimality: is there beta in O^+ with Tr(delta beta) < mu ?
  for (i = 1, #pts, my(y = pts[i][2], Gd, Q, ok = 1);
    Gd = real(M~ * matdiagonal(y~)^2 * M);   \\ sum_j y_j^2 x_j^2
    Q = qfminim(Gd, mu^2 * (1 + 1e-9), , 2)[3];
    for (k = 1, #Q, my(xe = M * Q[,k], s = sum(j = 1, d, y[j] * xe[j]));
      if (vecmin(xe~) > 0 && s < mu - 1e-9, ok = 0; break);
      if (vecmax(xe~) < 0 && -s < mu - 1e-9, ok = 0; break));
    smin += ok);
  my(vol = if (d == 3, 3*sqrt(3)*(c/9)^2, 0));
  [D, cnt, if (vol, vol * sqrt(D) / sqrt(d), "-"), smin];
}
default(realprecision, 60);
L = [x^3 - 300*x - 7, x^3 - 1000*x - 1, x^3 - 2000*x - 13, x^3 - x^2 - 3000*x + 11];
F = "../results/etype/selfmin_box.txt";
write(F, "\\\\ [polynomial, disc, #points in box (mu = 1), vol/covol, #self-minimal among them]");
{ for (i = 1, #L, my(r = boxcount(L[i], 1)); r[3] = Strprintf("%.2f", r[3]); print(L[i], " ", r); write(F, concat([L[i]], r))); }
