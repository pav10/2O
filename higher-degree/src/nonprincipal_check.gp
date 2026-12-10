\\ gp -q lift6.gp field6.gp condN.gp witness.gp nonprincipal_check.gp   (run from higher-degree/src)
\\ Cheap necessary conditions for fields with non-principal codifferent (KY1, Corollary 4.5, needs d <= 43):
\\ units of every signature, and every totally positive unit is a square.
default(parisizemax, 2*10^9);
unitsigns(bnf) =
{   \\ rank over F_2 of the sign map on U = <-1, fundamental units>; all signatures <=> rank d
  my(d = poldegree(bnf.pol), S = bnfsignunit(bnf), A);
  A = matrix(d, #S + 1, i, j, if (j <= #S, (1 - S[i, j]) / 2, 1));
  matrank(Mod(A, 2));
}
npcheck(P) =
{
  my(bnf = bnfinit(P, 1), nf = bnf.nf, d = poldegree(P), r);
  r = unitsigns(bnf);
  [Str("h=", bnf.no, " cyc=", bnf.cyc), Str("codifferent principal: ", bnfisprincipal(bnf, idealinv(nf, nf.diff), 0) == 0 * bnf.cyc~),
   Str("sign rank ", r, "/", d, if (r == d, " (all signatures)", " -> FAILS KY1 Cor. 4.5"))];
}

\\ (N)-witness for a field with non-principal codifferent (needs lift6.gp field6.gp condN.gp witness.gp),
\\ confirmed by rerunning condN.gp at every Galois conjugate of the witness ((N) is invariant under Aut(K)).
npwitness(P, Tmax) =
{
  my(r = findwitness2(P, Tmax), nf, NI, G, conf);
  if (r[2] != "WITNESS", return([P, npcheck(P), r[2..#r]]));
  nf = nfinit(P); NI = Ninit(ordinit(P, nf.zk)); G = nfgaloisconj(nf);
  conf = vector(#G, i, condN(NI, lift(Mod(subst(lift(Mod(r[3], P)), x, Mod(G[i], P)), P))) === 0);
  [P, npcheck(P), Str("witness Tr=", r[5], " minpoly ", r[7], " (N) fails at ", vecsum(conf), "/", #G, " conjugates")];
}
