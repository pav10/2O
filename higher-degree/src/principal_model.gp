\\ gp -q principal_model.gp < /dev/null   (run from higher-degree/)
\\ Principal codifferent with L = (O, Tr(delta0 x y)) isometric to Z^d (orthonormal basis of units), m(K) = 1.
\\ Siegel: |D|^{3/2} zeta_K(2)/(4 pi^2)^d <= |b_1| d + sum_{l >= 2} |b_l| N_l(d) sigmax((l/d)^d |D|), where
\\ N_l(d) = sum_k binom(d,k) c_k(l), c_k(l) = #{k x k psd matrices, positive integer diagonal, trace l,
\\ off-diagonal in Z (classical forms) or (1/2)Z (all Z-forms)} from results/etype/psd_counts.txt,
\\ and sigmax(X) is Robin's bound for the divisor sum of an integer <= X.
\\ Prints the resulting upper bound for the root discriminant, for both kinds of forms.
default(realprecision, 30);
siegelb(w) = { my(mf = mfinit([1, w], 4), B = mfbasis(mf), r = #B, M, y); M = matrix(#B, r, j, l, mfcoefs(B[j], r)[l + 1]); y = vector(#B, j, mfcoefs(B[j], 0)[1])~; matsolve(M, y); }
CNT = Map();
{ my(F = readvec("results/etype/psd_counts.vec")); for (i = 1, #F, mapput(CNT, [F[i][1], F[i][2], F[i][3]], F[i][4])); }
Nl(mode, d, l) = sum(k = 1, min(l, d), binomial(d, k) * mapget(CNT, [mode, l, k]));
sigmax(X) = if (X < 1, 0, if (X < 3, 4, exp(Euler) * X * log(log(X)) + 0.6483 * X / log(log(X))));
bound(mode, d) =
{
  my(b = siegelb(2 * d), r = #b, f, lo = 0., hi = 1000.);
  if (!mapisdefined(CNT, [mode, r, min(r, d)]), return(-1));
  f = (t -> exp(1.5 * t) / (4 * Pi^2)^d - (abs(b[1]) * d + sum(l = 2, r, abs(b[l]) * Nl(mode, d, l) * sigmax((l / d)^d * exp(t)))));
  for (i = 1, 200, my(mid = (lo + hi) / 2); if (f(mid) > 0, hi = mid, lo = mid));
  exp(hi / d);
}
{
  for (d = 2, 43, my(c = bound(1, d), a = bound(2, d));
    printf("d=%2d r_d=%d  root-disc bound: classical forms %s, all forms %s\n", d, #siegelb(2 * d),
      if (c < 0, "n/a", Strprintf("%.3f", c)), if (a < 0, "n/a", Strprintf("%.3f", a))));
}
