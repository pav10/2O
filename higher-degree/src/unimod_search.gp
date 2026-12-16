\\ Odd unimodular lattices of rank n <= 23 without vectors of norm 1, by random p-neighbours of Z^n (Chenevier,
\\ "Unimodular hunting", arXiv:2410.18788, Section 3).  In rank n <= 23 such a lattice is determined by its root
\\ system (loc. cit., Section 1.5), and their numbers are 1, 1, 1, 1, 1, 4, 3, 12, 12, 28, 49 for n = 12, 14, ..., 23
\\ (loc. cit., Table 1.2).  We stop when that many distinct root systems have been found.
\\ Usage (from higher-degree/):  echo 'search(20, 12)' | gp -q src/unimod_search.gp  -> results/etype/unimod/rank20.txt
default(parisizemax, 2000000000);
neighbour(n, d) = {
  my(x, t, xp, gens, B, G, U);
  until(x[1] % d != 0 && (x~ * x) % d == 0, x = vector(n, i, random(d))~);
  t = lift(Mod(-(x~ * x) / d, d) / Mod(2 * x[1], d));
  xp = x; xp[1] += d * t;
  gens = matrix(n, n + 1);
  gens[1, 1] = d * d;
  for (i = 2, n, my(c = lift(Mod(x[i], d) / Mod(x[1], d))); gens[i, i] = d; gens[1, i] = -c * d);
  for (i = 1, n, gens[i, n + 1] = xp[i]);
  B = mathnf(gens); G = B~ * B / d^2;
  if (denominator(G) != 1 || matdet(G) != 1, error("not unimodular"));
  U = qflllgram(G); U~ * G * U;
}
\\ root system as a sorted list of components ["A", r] etc.
rootsys(G) = {
  my(V = qfminim(G, 2)[3], R, m, comp, c = 0, out = List(), S, rk, N, st, a);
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
    listput(~out, if (N == rk * (rk + 1), ["A", rk], N == 2 * rk * (rk - 1) && rk >= 4, ["D", rk],
              N == 72 && rk == 6, ["E", 6], N == 126 && rk == 7, ["E", 7], N == 240 && rk == 8, ["E", 8], error("type"))));
  vecsort(Vec(out), , 4);
}
\\ 2-neighbour of a lattice with Gram matrix G along v (v.v = 0 mod 4, v not in 2L): {x : x.v even} + Z v/2.
neighbour2(G, v) = {
  my(n = #G, a = G * v, i0, gens, B, H, U);
  i0 = 0; for (i = 1, n, if (a[i] % 2, i0 = i; break));
  if (!i0, return(0));
  gens = matrix(n, n + 1);
  for (i = 1, n, gens[i, i] = 2; if (i != i0 && a[i] % 2, gens[i0, i] = -2));
  gens[i0, i0] = 4;
  for (i = 1, n, gens[i, n + 1] = v[i]);
  B = mathnf(gens); H = B~ * G * B / 4;
  if (denominator(H) != 1 || matdet(H) != 1, return(0));
  U = qflllgram(H); U~ * H * U;
}
\\ random v = sum of a few short vectors of G with v.v = 0 mod 4
rand2(G) = {
  my(V = qfminim(G, 3)[3], v, n = #G);
  for (t = 1, 50,
    v = sum(j = 1, 2 + random(4), (2 * random(2) - 1) * V[, random(#V) + 1]);
    if ((v~ * G * v) % 4 == 0 && content(v) % 2, return(v)));
  0;
}
savefound(found, f, n, target, known, nseeds, tries) = {
  write1(f, ""); my(fh = fileopen(f, "w"));
  filewrite(fh, Str("# rank ", n, ": ", #found, " lattices without norm-1 vectors with roots (target ", target, ", plus ", known, " known without roots), ", nseeds, " constructed, ", tries, " neighbours (src/unimod_search.gp)"));
  foreach(found, e, filewrite(fh, Str(e[1][1])); filewrite(fh, Str(e[1][2])));
  fileclose(fh);
}
\\ seeds: Gram matrices constructed directly (src/unimod_construct.gp); known: number of lattices known to exist but
\\ not searched for (the shorter Leech lattice in rank 23, which has minimum 3).
search(n, target, maxtries = 10^6, seeds = [], known = 0) = {
  my(found = Map(), tries = 0, f = Str("results/etype/unimod/rank", n, ".txt"), G, rs, ps = [3, 5, 7, 11, 13, 17]);
  setrand(n);
  for (i = 1, #seeds, G = seeds[i];
    if (matdet(G) != 1 || qfminim(G, 1)[1], error("bad seed"));
    rs = rootsys(G); mapput(~found, rs, G); print(n, ": ", rs, " constructed"));
  target -= known;
  while (#found < target && tries < maxtries,
    tries++;
    if (tries % 2 && #found,
      \\ a 2-neighbour of a lattice already found
      my(L = Mat(found), H = L[random(matsize(L)[1]) + 1, 2], v = rand2(H)); G = if (v, neighbour2(H, v), 0),
      G = neighbour(n, ps[random(#ps) + 1]));
    if (G && qfminim(G, 1)[1] == 0 && qfminim(G, 2)[1],
      rs = rootsys(G);
      if (!mapisdefined(found, rs), mapput(~found, rs, G); print(n, ": ", rs, " after ", tries);
        savefound(found, f, n, target, known, #seeds, tries))));
  savefound(found, f, n, target, known, #seeds, tries);
}
