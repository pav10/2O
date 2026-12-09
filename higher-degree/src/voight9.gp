\\ gp -q voight9.gp < /dev/null   (run from higher-degree/src)
\\ The 11 totally real nonic fields with root discriminant <= 14 (Voight, ANTS VIII, Table 5).
\\ Cheap tests from notes/degrees6-7.pdf (valid for d <= 44, resp. d <= 20, by Lemma floor43):
\\   nu = min Var on O_K \ Z; for every x in O_K \ Z with Var(x) <= nu + 4, the rungs a = x - n, n' - x
\\   (totally positive, not rational) must have tau(a) >= nu (budget-cost), and must be squares in O_K
\\   if tau(a) < min(3nu/2, nu + 3/4) (square dichotomy).  The first violation is printed.
default(realprecision, 60); default(parisizemax, 2*10^9);
{
  V9 = [x^9-9*x^7+24*x^5-2*x^4-20*x^3+3*x^2+5*x-1, x^9-9*x^7-2*x^6+22*x^5+5*x^4-17*x^3-4*x^2+4*x+1,
  x^9-x^8-9*x^7+4*x^6+26*x^5-2*x^4-25*x^3-x^2+7*x+1, x^9-2*x^8-9*x^7+11*x^6+28*x^5-18*x^4-34*x^3+8*x^2+13*x+1,
  x^9-2*x^8-7*x^7+11*x^6+18*x^5-17*x^4-19*x^3+6*x^2+7*x+1, x^9-x^8-8*x^7+7*x^6+21*x^5-15*x^4-20*x^3+10*x^2+5*x-1,
  x^9-4*x^8-3*x^7+29*x^6-26*x^5-24*x^4+34*x^3-2*x^2-5*x+1, x^9-9*x^7-x^6+23*x^5+4*x^4-19*x^3-3*x^2+4*x+1,
  x^9-3*x^8-4*x^7+15*x^6+4*x^5-22*x^4-x^3+10*x^2-1, x^9-3*x^8-5*x^7+17*x^6+7*x^5-30*x^4-x^3+16*x^2-2*x-1,
  x^9-2*x^8-8*x^7+12*x^6+15*x^5-17*x^4-8*x^3+8*x^2+x-1];
}
Y = varhigher("Y");
emb(z) = real(conjvec(z));
var(z) = my(e = emb(z), m = vecsum(e) / #e); sum(i = 1, #e, (e[i] - m)^2) / #e;
test(P) =
{
  my(nf = nfinit(P), d = 9, zk = vector(9, i, Mod(nf.zk[i], P)), B, G, V, nu, best = [], verdict = "passes");
  \\ variance lattice on O/Z: basis zk[2..9] (zk[1] = 1), Gram of d*Var
  B = vector(8, i, zk[i + 1]);
  G = matrix(8, 8, i, j, my(a = B[i], b = B[j]); d * trace(a * b) - trace(a) * trace(b)) / d;
  nu = qfminim(G, , 1, 2)[2] / d;
  V = qfminim(G, d * (nu + 4) + 1e-9, , 2)[3];
  for (k = 1, #V, my(xx = sum(i = 1, 8, V[i, k] * B[i]), e = emb(xx), n1 = ceil(vecmin(e)) - 1, n2 = floor(vecmax(e)) + 1);
    foreach([xx - n1, n2 - xx], a,
      my(t = trace(a) / d);
      if (t < nu - 1e-12, return([nu, "BUDGET-COST fails", lift(a), t]));
      if (t < min(3 * nu / 2, nu + 3 / 4) - 1e-12 && !issq(nf, lift(a)),
        return([nu, "SQUARE DICHOTOMY fails", lift(a), t]))));
  [nu, verdict];
}
issq(K, b) = #nfroots(K, Y^2 - b) > 0;
{
  for (i = 1, #V9, my(P = V9[i], D = nfdisc(P), r = test(P));
    printf("%2d d_K=%d rd=%.3f nu=%.4f: %s\n", i, D, D^(1/9.), r[1], r[2..#r]));
}
