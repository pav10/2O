\\ Rank-18 odd unimodular lattices without vectors of norm 1 (roadmap, Corollary 6.9): random d-neighbours of Z^18,
\\ d an odd prime, as in Chenevier, "Unimodular hunting" (arXiv:2410.18788), Section 3.  There are exactly 4 such
\\ lattices (loc. cit., Table 1.2); four with distinct root systems found here are therefore all of them.
\\ Run from higher-degree/:  gp -q src/rank18_search.gp < /dev/null  -> results/etype/rank18.txt
n = 18;
neighbour(d) = {
  my(x, t, xp, gens, B, G);
  until(x[1] % d != 0 && (x~ * x) % d == 0, x = vector(n, i, random(d))~);
  \\ x' = x + d t e_1 with x'.x' = 0 mod d^2
  t = lift(Mod(-(x~ * x) / d, d) / Mod(2 * x[1], d));
  xp = x; xp[1] += d * t;
  gens = matrix(n, n + 1);
  gens[1, 1] = d * d;
  for (i = 2, n, my(c = lift(Mod(x[i], d) / Mod(x[1], d))); gens[i, i] = d; gens[1, i] = -c * d);
  for (i = 1, n, gens[i, n + 1] = xp[i]);
  B = mathnf(gens);
  G = B~ * B / d^2;
  if (denominator(G) != 1 || matdet(G) != 1, error("not unimodular"));
  qflllgram(G) ~ * G * qflllgram(G);
}
\\ root system: components of the graph on positive roots with edges at inner product +-1; type from (rank, #roots)
rootsys(G) = {
  my(V = qfminim(G, 2)[3], R, m, comp, c = 0, out = List(), S, rk, N, typ, st, a);
  R = [V[, i] | i <- [1..#V], V[, i]~ * G * V[, i] == 2];
  m = #R; comp = vector(m);
  for (i = 1, m,
    if (!comp[i],
      c++; comp[i] = c; st = List([i]);
      while (#st,
        a = st[#st]; listpop(~st);
        for (j = 1, m, if (!comp[j] && abs(R[a]~ * G * R[j]) == 1, comp[j] = c; listput(~st, j))))));
  for (k = 1, c,
    S = [R[i] | i <- [1..m], comp[i] == k];
    rk = matrank(Mat(S)); N = 2 * #S;
    typ = if (N == rk * (rk + 1), Str("A", rk), N == 2 * rk * (rk - 1) && rk >= 4, Str("D", rk),
              N == 72 && rk == 6, "E6", N == 126 && rk == 7, "E7", N == 240 && rk == 8, "E8", Str("?", rk, "_", N));
    listput(~out, typ));
  vecsort(Vec(out), , 4);
}
main() = {
  my(found = Map(), tries = 0, f = "results/etype/rank18.txt");
  setrand(1);
  while (#found < 4 && tries < 20000,
    tries++;
    my(d = [3, 5, 7, 11, 13][random(5) + 1], G = neighbour(d));
    if (#qfminim(G, 1)[3] == 0,
      my(rs = rootsys(G), key = Str(rs), N2 = qfminim(G, 2)[1]);
      if (!mapisdefined(found, key),
        mapput(~found, key, [N2, G]);
        print("found ", rs, "  roots ", N2, "  after ", tries, " neighbours"))));
  write(f, "# The 4 odd unimodular lattices of rank 18 without vectors of norm 1 (src/rank18_search.gp): root system, number of roots, Gram matrix");
  foreach(found, e, write(f, e[1][1], "  ", e[1][2][1]); write(f, "  Gram ", e[1][2][2]));
  print("neighbours tried: ", tries);
}
main();
