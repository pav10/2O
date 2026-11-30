/* Count k x k symmetric positive semidefinite matrices S with positive integer diagonal,
   trace l, and off-diagonal entries in Z (mode 1) or (1/2)Z (mode 2).
   Incremental LDL^T in double precision; entries are multiples of 1/2 with |S_ij| <= 8,
   so nonzero pivots are >= 1/4^k-ish and a tolerance of 1e-9 decides exactly.
   usage: psdcount mode lmax  -> prints c_k(l) for 1 <= k <= l <= lmax */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define MAXK 12
#define TOL 1e-9
static int K, mode; static double S[MAXK][MAXK], Lm[MAXK][MAXK], D[MAXK]; static int diag[MAXK];
static long long cnt;
static void row(int i, int j, double partialD);
static void place(int i) {
  if (i == K) { cnt++; return; }
  S[i][i] = diag[i];
  row(i, 0, (double)diag[i]);
}
/* choose S[i][j] for j<i; partialD = S_ii - sum_{p<j} L_ip^2 D_p */
static void row(int i, int j, double partialD) {
  if (j == i) { if (partialD < -TOL) return; D[i] = partialD < TOL ? 0.0 : partialD; place(i + 1); return; }
  double lim = sqrt((double)diag[i] * diag[j]) + TOL; double step = (mode == 2) ? 0.5 : 1.0;
  for (double v = -floor(lim / step) * step; v <= lim; v += step) {
    S[i][j] = S[j][i] = v;
    double r = v; for (int p = 0; p < j; p++) r -= Lm[i][p] * D[p] * Lm[j][p];
    double nd;
    if (D[j] > TOL) { Lm[i][j] = r / D[j]; nd = partialD - Lm[i][j] * Lm[i][j] * D[j]; }
    else { if (fabs(r) > TOL) continue; Lm[i][j] = 0; nd = partialD; }
    if (nd < -TOL) continue;
    row(i, j + 1, nd);
  }
}
static void comps(int i, int rem) {
  if (i == K - 1) { diag[i] = rem; place(0); return; }
  for (int a = 1; a <= rem - (K - 1 - i); a++) { diag[i] = a; comps(i + 1, rem - a); }
}
int main(int argc, char **argv) {
  mode = atoi(argv[1]); int lmax = atoi(argv[2]);
  for (int l = 1; l <= lmax; l++) for (K = 1; K <= l; K++) {
    cnt = 0; comps(0, l); printf("%d %d %d %lld\n", mode, l, K, cnt); fflush(stdout);
  }
  return 0;
}
