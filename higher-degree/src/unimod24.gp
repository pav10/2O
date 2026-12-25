\\ Unimodular lattices of rank 24 without vectors of norm 1: the 156 odd ones (Borcherds; Chenevier, "Unimodular
\\ hunting", arXiv:2410.18788, Table 1.2) and the 24 Niemeier lattices, by random p-neighbours of Z^24 and
\\ 2-neighbours of the lattices already found, as in src/unimod_search.gp.  In rank 24 the root system does not
\\ determine an odd lattice (loc. cit., Section 1.5: two lattices with root system 8A1 4A3), so a lattice is recorded
\\ under the invariant [parity, root system, N_3, multiset over the norm-3 vectors v of #{roots r : r.v = 1}];
\\ distinct invariants mean non-isometric lattices, and we stop when 156 odd ones with roots or norm 3 vectors are
\\ found (the odd Leech lattice has no roots) and 23 even ones with roots (the Leech lattice is known).
\\ Usage (from higher-degree/):  gp -q src/unimod_search.gp src/unimod24.gp, then search24(seed, maxtries)
\\   -> results/etype/unimod/rank24_<seed>.txt
\\ invariant: [even, root system, N_3, histogram of the tuples (per norm-3 vector v, sorted over the components of the
\\ root system) of #{roots r in the component : r.v = +-1}]
inv24(G) = {
  my(V = qfminim(G, 3)[3], R, T, ev, M, comp, c = 0, st, a, m, tup, H = Map(), out);
  ev = vecsum([G[i, i] % 2 | i <- [1..#G]]) == 0;
  R = [V[, i] | i <- [1..#V], V[, i]~ * G * V[, i] == 2];
  T = [V[, i] | i <- [1..#V], V[, i]~ * G * V[, i] == 3];
  m = #R; comp = vector(m);
  for (i = 1, m,
    if (!comp[i],
      c++; comp[i] = c; st = List([i]);
      while (#st,
        a = st[#st]; listpop(~st);
        for (j = 1, m, if (!comp[j] && abs(R[a]~ * G * R[j]) == 1, comp[j] = c; listput(~st, j))))));
  if (#T && m,
    M = Mat(T)~ * G * Mat(R);
    for (i = 1, #T,
      tup = vector(c); for (j = 1, m, if (abs(M[i, j]) == 1, tup[comp[j]]++));
      tup = vecsort(tup);
      mapput(~H, tup, if (mapisdefined(H, tup), mapget(H, tup), 0) + 1)));
  out = vecsort(Mat(H)~, , 0);
  [ev, rootsys(G), 2 * #T, if (#H, [out[, j] | j <- [1..matsize(out)[2]]], [])];
}
save24(found, f, tries) = {
  my(fh = fileopen(f, "w"), ne = 0, no = 0);
  foreach(found, e, if (e[1][1][1], ne++, no++));
  filewrite(fh, Str("# rank 24: ", no, " odd and ", ne, " even lattices without norm-1 vectors, ", tries, " neighbours (src/unimod24.gp)"));
  foreach(found, e, filewrite(fh, Str(e[1][1])); filewrite(fh, Str(e[1][2])));
  fileclose(fh);
}
search24(seed, maxtries = 10^7, todd = 156, teven = 23) = {
  my(found = Map(), tries = 0, f = Str("results/etype/unimod/rank24_", seed, ".txt"), G, key, ps = [3, 5, 7, 11, 13, 17],
     no = 0, ne = 0, L);
  setrand(seed);
  while ((no < todd || ne < teven) && tries < maxtries,
    tries++;
    if (tries % 2 && #found,
      L = Mat(found); my(H = L[random(matsize(L)[1]) + 1, 2], v = rand2(H)); G = if (v, neighbour2(H, v), 0),
      G = neighbour(24, ps[random(#ps) + 1]));
    if (G && qfminim(G, 1)[1] == 0 && qfminim(G, 3)[1],
      key = inv24(G);
      if (!mapisdefined(found, key), mapput(~found, key, G); if (key[1], ne++, no++);
        print("24: ", key, " after ", tries, " (", no, " odd, ", ne, " even)");
        save24(found, f, tries))));
  save24(found, f, tries);
}
\\ the two even neighbours of an odd unimodular lattice of rank 24: {x : x.w even} + Z w/2 for a characteristic vector
\\ w (w.x = x.x mod 2), and the same with w + 2y, y.w odd
charvec(G) = { my(n = #G, M = matrix(n, n, i, j, Mod(G[i, j], 2)), b = vector(n, i, Mod(G[i, i], 2))~); lift(matsolve(M, b)); }
evenpair(G) = {
  my(w = charvec(G), y, out = List(), H);
  for (i = 1, #G, my(e = vector(#G)~); e[i] = 1; if ((e~ * G * w) % 2, y = e; break));
  foreach([w, w + 2 * y], v, H = neighbour2(G, v); if (H, listput(~out, H)));
  Vec(out);
}
\\ Niemeier lattices from a vector L of Gram matrices of odd lattices: records the even neighbours by root system (a
\\ Niemeier lattice is determined by its root system; the Leech lattice, without roots, has key [])
niemeier24(L, out, src) = {
  my(found = Map(), rs);
  for (i = 1, #L,
    foreach(evenpair(L[i]), H,
      rs = rootsys(H); if (!mapisdefined(found, rs), mapput(~found, rs, H); print(rs))));
  my(fh = fileopen(out, "w"));
  filewrite(fh, Str("# rank 24: ", #found, " even unimodular lattices (Niemeier) as even neighbours of the odd lattices of ", src, " (src/unimod24.gp)"));
  foreach(found, e, filewrite(fh, Str(e[1][1])); filewrite(fh, Str(e[1][2])));
  fileclose(fh);
}
\\ Second phase: random 2-neighbours of the even lattices found, along a uniformly random class v in N/2N, adjusted
\\ by 2 e_i to v.v = 4 mod 8 (odd neighbour) or 0 mod 8 (even neighbour).  Every odd lattice of rank 24 is an odd
\\ 2-neighbour of each of its two even neighbours, and every Niemeier lattice is a 2-neighbour of another one.
\\ ODD, EVEN: Gram matrices found so far (keys recomputed).
search24b(seed, ODD, EVEN, maxtries = 10^6, todd = 156, teven = 24) = {
  my(found = Map(), ev = List(), tries = 0, f = Str("results/etype/unimod/rank24b_", seed, ".txt"), G, H, v, key, no = 0, ne = 0, a, i0, want);
  setrand(seed);
  foreach(concat(ODD, EVEN), G, key = inv24(G); if (!mapisdefined(found, key), mapput(~found, key, G); if (key[1], ne++; listput(~ev, G), no++)));
  print("start: ", no, " odd, ", ne, " even");
  while ((no < todd || ne < teven) && tries < maxtries,
    tries++;
    H = ev[random(#ev) + 1];
    v = vector(24, i, random(2))~; if (!v, next);
    a = v~ * H * v; if (a % 4, next);
    want = random(2) * 4;                                  \\ 4: odd neighbour, 0: even neighbour
    if (a % 8 != want, i0 = 0; my(w = H * v); for (i = 1, 24, if (w[i] % 2, i0 = i; break)); if (!i0, next); v[i0] += 2);
    G = neighbour2(H, v);
    if (G && qfminim(G, 1)[1] == 0,
      key = inv24(G);
      if (!mapisdefined(found, key), mapput(~found, key, G); if (key[1], ne++; listput(~ev, G), no++);
        print("24: ", key, " after ", tries, " (", no, " odd, ", ne, " even)");
        save24(found, f, tries))));
  save24(found, f, tries);
}
\\ Third phase: as search24b, with the even neighbours of every odd lattice found (so the Leech lattice, from the odd
\\ Leech lattice) and with odd parents too (uniform v in L/2L with v.v = 0 mod 4).
search24c(seed, ODD, EVEN, maxtries = 10^6, todd = 156, teven = 24) = {
  my(found = Map(), par = List(), tries = 0, f = Str("results/etype/unimod/rank24c_", seed, ".txt"), G, H, v, k, no = 0, ne = 0, a, i0, want, C);
  setrand(seed);
  C = concat(ODD, EVEN); foreach(ODD, G, C = concat(C, evenpair(G)));
  foreach(C, G, k = inv24(G); if (!mapisdefined(found, k), mapput(~found, k, G); if (k[1], ne++, no++); listput(~par, G)));
  print("start: ", no, " odd, ", ne, " even"); save24(found, f, 0);
  while ((no < todd || ne < teven) && tries < maxtries,
    tries++;
    H = par[random(#par) + 1];
    v = vector(24, i, random(2))~; if (!v, next);
    a = v~ * H * v; if (a % 4, next);
    if (vecsum([H[i, i] % 2 | i <- [1..24]]) == 0,
      want = random(2) * 4;
      if (a % 8 != want, i0 = 0; my(w = H * v); for (i = 1, 24, if (w[i] % 2, i0 = i; break)); if (!i0, next); v[i0] += 2));
    G = neighbour2(H, v);
    if (G && qfminim(G, 1)[1] == 0,
      k = inv24(G);
      if (!mapisdefined(found, k), mapput(~found, k, G); if (k[1], ne++, no++); listput(~par, G);
        print("24: ", k, " after ", tries, " (", no, " odd, ", ne, " even)"); save24(found, f, tries))));
  save24(found, f, tries);
}
