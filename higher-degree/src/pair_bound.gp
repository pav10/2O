\\ gp -q src/pair_bound.gp < /dev/null > results/etype/pair_bound.txt   (run from higher-degree/)
\\ rho_d = max over 0 < a < 1 of 1/c_d(a), where c_d(a) is the maximum over unit vectors r in R^d of
\\ prod_i r_i^{2a/d} prod_{i<j} |r_i^2 - r_j^2|^{2(1-a)/(d(d-1))}.  The maximiser is t_i = r_i^2 proportional to the zeros
\\ of the Laguerre polynomial L_d^{(alpha)}, alpha = a(d-1)/(1-a) - 1 (Stieltjes).  If the codifferent is delta_0 O_K with
\\ delta_0 >> 0 and (O_K, Tr(delta_0 x y)) is isometric to Z^d, then |Delta_K|^{1/d} >= rho_d (notes, Theorem 5.2).
default(realprecision, 60);
cval(d, a) =
{
  my(b = 1 - a, al = a * (d - 1) / b - 1, P, z, t, s);
  P = sum(k = 0, d, binomial(d + al, d - k) * (-'x)^k / k!);
  z = real(polroots(P)); s = vecsum(z); t = vector(d, i, z[i] / s);
  exp((a / d) * sum(i = 1, d, log(t[i])) + (2 * b / (d * (d - 1))) * sum(i = 1, d, sum(j = i + 1, d, log(abs(t[i] - t[j])))));
}
best(d) =
{
  my(lo = 1e-6, hi = 1 - 1e-6, g = (sqrt(5) - 1) / 2, x1, x2, f1, f2);
  x1 = hi - g * (hi - lo); x2 = lo + g * (hi - lo); f1 = cval(d, x1); f2 = cval(d, x2);
  for (k = 1, 60, if (f1 < f2, hi = x2; x2 = x1; f2 = f1; x1 = hi - g * (hi - lo); f1 = cval(d, x1),
                               lo = x1; x1 = x2; f1 = f2; x2 = lo + g * (hi - lo); f2 = cval(d, x2)));
  [(lo + hi) / 2, cval(d, (lo + hi) / 2)];
}
{
  print("# d  a  rho_d  rho_d/d");
  for (d = 2, 43, my(v = best(d)); printf("%2d %.4f %.4f %.4f\n", d, v[1], 1 / v[2], 1 / (v[2] * d)));
}
