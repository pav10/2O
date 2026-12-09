\\ gp -q src/hermite_floor.gp < /dev/null > results/hermite_floor.txt   (run from higher-degree/)
\\ Lower bounds for s/gamma_s^2, the constant of the tensor floor (notes/degrees6-7.pdf, Lemma 3.2):
\\ exact gamma_s for s <= 8, Blichfeldt's bound gamma_s <= (2/pi) Gamma(2+s/2)^(2/s) for s >= 9.
default(realprecision, 30);
ex = [1, 4/3, 2^(2/3), 2, 8^(2/5), (64/3)^(1/3), 64^(2/7), 4];
f(s) = if (s <= 8, s / ex[s], s / ((2/Pi) * gamma(2 + s/2)^(2/s))^2);
{
  print("# s  lower bound for s/gamma_s^2");
  for (s = 1, 46, printf("%2d %.4f\n", s, f(s)));
  my(a = 0, b = 0); for (s = 1, 46, if (!a && f(s) < 1, a = s); if (!b && s >= 2 && f(s) < 3/2, b = s));
  printf("# >= 1 for s <= %d, >= 3/2 for 2 <= s <= %d\n", a - 1, b - 1);
}
