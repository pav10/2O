\\ Lower bounds for the root discriminant of a totally real field of degree n.
\\ GRH: Poitou's explicit formula with Odlyzko's test function F(x) = f(x/c),
\\   f(y) = (1-y) cos(pi y) + sin(pi y)/pi on [0,1], f = 0 beyond:
\\   log|d| >= n (gamma + log 8pi + pi/2) - n L1(F) - n L2(F) - 4 int_0^c F(x) cosh(x/2) dx,
\\   L1 = int_0^oo (1-F)/(2 cosh(x/2)) dx,  L2 = int_0^oo (1-F)/(2 sinh(x/2)) dx,
\\ maximised over c on a grid of step 0.05 (any c gives a valid bound).
\\ Unconditional (Stark): log|d| >= n (log pi - psi(s/2)) - 2/s - 2/(s-1) for real s > 1.
\\ gp -q odlyzko_bounds.gp < /dev/null  writes results/etype/odlyzko_bounds.txt: n, GRH bound, Stark bound.
default(realprecision, 30);
odlf(y) = if (y >= 1, 0, (1 - y) * cos(Pi * y) + sin(Pi * y) / Pi);
grh(n, c) =
{
  my(L1, L2, P);
  L1 = intnum(x = 0, c, (1 - odlf(x / c)) / (2 * cosh(x / 2))) + intnum(x = c, [oo, 1/2], 1 / (2 * cosh(x / 2)));
  L2 = intnum(x = 0, c, (1 - odlf(x / c)) / (2 * sinh(x / 2))) + intnum(x = c, [oo, 1/2], 1 / (2 * sinh(x / 2)));
  P = 4 * intnum(x = 0, c, odlf(x / c) * cosh(x / 2));
  (n * (Euler + log(8 * Pi) + Pi / 2) - n * L1 - n * L2 - P) / n;
}
grhbest(n) = { my(best = -oo, bc); forstep (c = 0.5, 30, 0.05, my(v = grh(n, c)); if (v > best, best = v; bc = c)); [exp(best), bc]; }
stark(n) = { my(best = -oo); forstep (s = 1.01, 3, 0.001, best = max(best, (n * (log(Pi) - psi(s / 2)) - 2 / s - 2 / (s - 1)) / n)); exp(best); }
{ for (n = 2, 43, my(g = grhbest(n)); write("results/etype/odlyzko_bounds.txt", n, " ", Strprintf("%.3f", g[1]), " ", Strprintf("%.3f", stark(n)))); }
