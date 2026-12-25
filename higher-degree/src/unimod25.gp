\\ Rank 25: unimodular lattices without vectors of norm 1 (368 classes: Chenevier, arXiv:2410.18788, Table 1.2).
\\ Load after src/unimod_search.gp and src/unimod24.gp (for inv24, which is rank-independent).
\\ search25(seed, SEEDS): random 2-neighbours, along a uniformly random v in L/2L with v.v = 0 mod 4, of the lattices
\\ Z + L_24 (SEEDS, L_24 running over the 180 lattices of rank 24 without norm-1 vectors) and of the lattices found.
\\ Output: results/etype/unimod/rank25_<seed>.txt, invariant line then Gram line per lattice.
save25(found, f, tries) = {
  my(fh = fileopen(f, "w"));
  filewrite(fh, Str("# rank 25: ", #found, " lattices without norm-1 vectors, ", tries, " neighbours (src/unimod25.gp)"));
  foreach(found, e, filewrite(fh, Str(e[1][1])); filewrite(fh, Str(e[1][2])));
  fileclose(fh);
}
search25(seed, SEEDS, OLD = [], maxtries = 10^7, target = 368) = {
  my(found = Map(), par = List(), tries = 0, f = Str("results/etype/unimod/rank25_", seed, ".txt"), G, H, v, k, a, n = 25, last = 0);
  setrand(seed);
  foreach(SEEDS, G, listput(~par, G));
  foreach(OLD, G, k = inv24(G); if (!mapisdefined(found, k), mapput(~found, k, G); listput(~par, G)));
  print("start: ", #found);
  while (#found < target && tries < maxtries,
    tries++;
    H = par[random(#par) + 1];
    v = vector(n, i, random(2))~; if (!v, next);
    a = v~ * H * v; if (a % 4, next);
    G = neighbour2(H, v);
    if (G && qfminim(G, 1)[1] == 0,
      k = inv24(G);
      if (!mapisdefined(found, k), mapput(~found, k, G); listput(~par, G);
        print("25: ", k[2], " N3=", k[3], " after ", tries, " (", #found, ")");
        if (tries - last > 200 || #found >= target, save25(found, f, tries); last = tries))));
  save25(found, f, tries);
}
\\ Second phase: v = sum of 1 to 4 random vectors of norm <= 3 of the parent (reduced mod 2), which keeps more of its
\\ roots; parents are weighted towards those with many roots (the parent has the most roots among `picks` random picks).
search25b(seed, SEEDS, OLD, maxtries = 10^7, target = 368, picks = 2) = {
  my(found = Map(), par = List(), sv = List(), nr = List(), tries = 0, f = Str("results/etype/unimod/rank25b_", seed, ".txt"), G, H, v, k, a, n = 25, last = 0, i, j, V);
  setrand(seed);
  foreach(concat(SEEDS, OLD), G, V = qfminim(G, 3)[3]; listput(~par, G); listput(~sv, V); listput(~nr, #[1 | t <- [1..#V], V[, t]~ * G * V[, t] == 2]));
  foreach(OLD, G, k = inv24(G); if (!mapisdefined(found, k), mapput(~found, k, G)));
  print("start: ", #found);
  while (#found < target && tries < maxtries,
    tries++;
    i = random(#par) + 1; for (t = 2, picks, j = random(#par) + 1; if (nr[j] > nr[i], i = j));
    H = par[i]; V = sv[i];
    v = vector(n)~; for (t = 1, 1 + random(4), v += V[, random(#V) + 1]);
    v = v % 2; if (!v, next);
    a = v~ * H * v; if (a % 4, next);
    G = neighbour2(H, v);
    if (G && qfminim(G, 1)[1] == 0,
      k = inv24(G);
      if (!mapisdefined(found, k), mapput(~found, k, G); listput(~par, G); V = qfminim(G, 3)[3]; listput(~sv, V);
        listput(~nr, #[1 | t <- [1..#V], V[, t]~ * G * V[, t] == 2]);
        print("25b: ", k[2], " N3=", k[3], " after ", tries, " (", #found, ")");
        save25(found, f, tries); last = tries)));
  save25(found, f, tries);
}
