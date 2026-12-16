/* Orthonormal basis of (Z[omega], Tr(delta x y)), delta = (2 - omega)/p, for the real cyclotomic fields of
   conductor 61 and 67 (degrees 30 and 33; the lattice is Z^d, roadmap Cor. 4.4).  Writes the matrix
   E_{si} = sigma_s(delta)^{1/2} sigma_s(w_i) to results/etype/amgm/E{d}.txt.
   Run from higher-degree/:  gp -q src/cyclo_basis.gp < /dev/null */
default(realprecision, 80);
mk(p) = {
  my(n = (p-1)/2, S, de, G, U, Gr, E, f);
  S = matrix(n, n, s, k, 2*cos(2*Pi*k*s/p));          \\ sigma_s(b_k), b_k = zeta^k + zeta^-k, a Z-basis of Z[omega]
  de = vector(n, s, (2 - 2*cos(2*Pi*s/p))/p);
  G = matrix(n, n, j, k, round(sum(s=1,n, de[s]*S[s,j]*S[s,k])));
  U = qflllgram(G); Gr = U~*G*U;
  if (Gr != matid(n), error("not orthonormal after LLL"));
  E = matrix(n, n, s, i, sqrt(de[s]) * sum(k=1,n, S[s,k]*U[k,i]));
  print(p, " d=", n, " det=", matdet(G), " orth err ", vecmax(apply(abs, concat(Vec(E~*E - matid(n))))));
  f = fileopen(Str("results/etype/amgm/E", n, ".txt"), "w"); for(s=1,n, filewrite(f, strjoin(vector(n,i,strprintf("%.20g", E[s,i])), " "))); fileclose(f);
}
mk(61); mk(67);
quit;
