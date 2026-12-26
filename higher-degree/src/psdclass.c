/* Residue classes mod 2 of the half-integral matrices in S_l (roadmap, Lemma 6.25).
   Enumerates the k x k positive semidefinite matrices S with positive integer diagonal, trace l and off-diagonal
   entries in (1/2)Z (as psdcount.c, mode 2), and tallies them by their odd pattern: the set V of i with S_ii odd and
   the set E of pairs i<j with 2S_ij odd.  Two matrices on Z^d with the same pattern give elements w^t S w that are
   congruent modulo 2 O_K.  The odd support is V together with the endpoints of E; it is relabelled 0..s-1 in
   increasing order, and t = k - s counts the other coordinates (even diagonal, even entries 2S_ij).
   usage: psdclass l  -> lines "k s t vbits ebits count" */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXK 12
#define TOL 1e-9
static int K; static double S[MAXK][MAXK], Lm[MAXK][MAXK], D[MAXK]; static int diag[MAXK];
#define HBITS 24
#define HSIZE (1u << HBITS)
static unsigned long long *hkey; static long long *hcnt;
static void add(unsigned long long key) {
  unsigned long long h = (key * 0x9E3779B97F4A7C15ULL) >> (64 - HBITS);
  while (hkey[h] && hkey[h] != key) h = (h + 1) & (HSIZE - 1);
  if (!hkey[h]) hkey[h] = key;
  hcnt[h]++;
}
static void record(void) {
  int odd[MAXK], idx[MAXK], s = 0;
  for (int i = 0; i < K; i++) odd[i] = diag[i] & 1;
  for (int i = 0; i < K; i++) for (int j = 0; j < i; j++)
    if (((long)llround(2 * S[i][j])) & 1) { odd[i] |= 2; odd[j] |= 2; }
  for (int i = 0; i < K; i++) idx[i] = odd[i] ? s++ : -1;
  unsigned long long vb = 0, eb = 0;
  for (int i = 0; i < K; i++) if (idx[i] >= 0 && (diag[i] & 1)) vb |= 1ULL << idx[i];
  for (int i = 0; i < K; i++) for (int j = 0; j < i; j++)
    if (((long)llround(2 * S[i][j])) & 1) { int a = idx[j], b = idx[i]; eb |= 1ULL << (b * (b - 1) / 2 + a); }
  /* key: K (4 bits) | s (4) | vb (8) | eb (28) ; t = K - s */
  add(1ULL | ((unsigned long long)K << 1) | ((unsigned long long)s << 5) | (vb << 9) | (eb << 17));
}
static void row(int i, int j, double partialD);
static void place(int i) {
  if (i == K) { record(); return; }
  S[i][i] = diag[i];
  row(i, 0, (double)diag[i]);
}
static void row(int i, int j, double partialD) {
  if (j == i) { if (partialD < -TOL) return; D[i] = partialD < TOL ? 0.0 : partialD; place(i + 1); return; }
  double lim = sqrt((double)diag[i] * diag[j]) + TOL, step = 0.5;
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
  int l = atoi(argv[1]);
  hkey = calloc(HSIZE, sizeof *hkey); hcnt = calloc(HSIZE, sizeof *hcnt);
  for (K = 1; K <= l; K++) comps(0, l);
  for (unsigned h = 0; h < HSIZE; h++) if (hkey[h]) {
    unsigned long long k = hkey[h];
    int kk = (k >> 1) & 15, s = (k >> 5) & 15;
    printf("%d %d %d %llu %llu %lld\n", kk, s, kk - s, (k >> 9) & 255, (k >> 17) & ((1ULL << 28) - 1), hcnt[h]);
  }
  return 0;
}
