\\ gp -q src/siegel_rows.gp < /dev/null   (run from higher-degree/)
\\ For 2 <= d <= 43 writes results/etype/siegel_rows/exrel_d.txt: lines "n c_1 ... c_r", r = dim M_{2d}(SL_2(Z)),
\\ with a_n(f) = sum_j c_j a_j(f) for every f in M_{2d}; n = 0 (Siegel's coefficients b_j) and r < n <= 48.  Exact rationals.
LMAX = 48;
{
  for (d = 2, 43,
    my(mf = mfinit([1, 2 * d], 4), B = mfbasis(mf), r = #B, C, Mi, f);
    C = vector(r, j, mfcoefs(B[j], LMAX));
    Mi = matrix(r, r, l, j, C[j][l + 1])^(-1);
    f = Str("results/etype/siegel_rows/exrel_", d, ".txt"); system(Str("rm -f ", f));
    for (n = 0, LMAX, if (n >= 1 && n <= r, next);
      my(v = vector(r, j, C[j][n + 1]) * Mi, s = Str(n));
      for (j = 1, r, s = Str(s, " ", v[j])); write(f, s)));
}
