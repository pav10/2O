\\ Explicit unimodular lattices without vectors of norm 1 that random neighbours find only rarely (large automorphism
\\ groups): D_n^+ for n = 4 (mod 8) and orthogonal sums.  Load after src/unimod_search.gp:
\\   gp -q src/unimod_search.gp src/unimod_construct.gp script.gp
Dn(n) = { my(B = matrix(n, n)); for (i = 1, n - 1, B[i, i] = 1; B[i + 1, i] = -1); B[n - 1, n] = 1; B[n, n] = 1; B; }
\\ D_n^+ = D_n + Z (1/2, ..., 1/2); columns of B span 2 D_n^+
Dplus(n) = {
  my(gens = concat(2 * Dn(n), vector(n, i, 1)~), B = mathnf(gens)); B~ * B / 4;
}
E8() = Dplus(8);
blockdiag(A, B) = matconcat(matdiagonal([A, B]));
check(G, name) = {
  my(U = qflllgram(G)); G = U~ * G * U;
  print(name, ": rank ", #G, " det ", matdet(G), " norm-1 vectors ", qfminim(G, 1)[1], " roots ", rootsys(G));
  G;
}
\\ the unique lattice of rank n <= 17 without norm-1 vectors (n = 14, 15, 17), found as a p-neighbour of Z^n
firstof(n) = { my(G); setrand(n); until(qfminim(G, 1)[1] == 0, G = neighbour(n, 5)); G; }
