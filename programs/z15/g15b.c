/* g15b.c - Claude's independent check that Z_15^2 has no reducible 82-point set (M(15,2) <= 81).
   Written from the mathematical description only; no code from GPT-6.3 Astra was used or run.
   Portable C99 + OpenMP (gcc -O3 -fopenmp, or MSVC cl /O2 /openmp).

   Z_15^2 = F_3^2 x F_5^2.  Row s (s in F_3^2) = a reducible subset of F_5^2 (<= 10 points).
   A line {p, p+d, p+2d} of F_3^2 lifts to a copy of C3 x F_5^2 via t -> p + t d.
   An 82-point set has deficit 8 from 9 x 10.  cover82.py (separate) checks that every weight profile
   contains one of:
     I   three collinear 10s                          -> impossible since M(C3 x F_5^2) = 29
     II  star: a 10-row with 3 lines through it whose other two rows are >= 9
     III triangle of 10-rows, side completions >= 9,8,8, plus a further row >= 9
     IV  parallelogram A,B,E,D (E = B+D-A) with lines DA, AB, BE of weight 29
   This program excludes II, III (largest reducible extension < 82, by single-point extensions)
   and IV (no reducible configuration at all).                                                        */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef uint32_t u32;
typedef long long ll;
static int MID75[75 * 75];
static int MID225[225 * 225];
static int NEG25[25], ADD25[25][25];
static int NG = 0;
static unsigned char GMAPPT[480][25];
static u32 GTAB[480][5][32];   /* GL action on 5-bit chunks */
static u32 TTAB[25][5][32];    /* translations */
static int QUICK = 0;          /* quick mode for testing: limits work */

static int is_red(const int *U, int n, const int *MID, int N) {
  int mark[225]; int cnt[225], q[240]; int qh = 0, qt = 0, rem = 0, i, j;
  memset(mark, 0, sizeof(int) * N);
  for (i = 0; i < n; i++) { mark[U[i]] = 1; cnt[U[i]] = 0; }
  for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) { int m = MID[U[i] * N + U[j]]; if (mark[m]) cnt[m]++; }
  for (i = 0; i < n; i++) if (cnt[U[i]] == 0) q[qt++] = U[i];
  while (qh < qt) {
    int y = q[qh++]; mark[y] = 0; rem++;
    for (i = 0; i < n; i++) { int z = U[i]; if (!mark[z]) continue; { int m = MID[y * N + z]; if (mark[m]) { if (--cnt[m] == 0) q[qt++] = m; } } }
  }
  return rem == n;
}
static u32 gmap(int g, u32 m) { return GTAB[g][0][m & 31] | GTAB[g][1][(m >> 5) & 31] | GTAB[g][2][(m >> 10) & 31] | GTAB[g][3][(m >> 15) & 31] | GTAB[g][4][(m >> 20) & 31]; }
static u32 tmap(int w, u32 m) { return TTAB[w][0][m & 31] | TTAB[w][1][(m >> 5) & 31] | TTAB[w][2][(m >> 10) & 31] | TTAB[w][3][(m >> 15) & 31] | TTAB[w][4][(m >> 20) & 31]; }
static u32 negm(u32 m) { u32 r = 0; int p; for (p = 0; p < 25; p++) if (m >> p & 1) r |= 1u << NEG25[p]; return r; }
static int popc(u32 m) { int c = 0; while (m) { m &= m - 1; c++; } return c; }
static int red25(u32 m) { int U[25], n = 0, p; for (p = 0; p < 25; p++) if (m >> p & 1) U[n++] = p; return is_red(U, n, MID75, 75); }

static u32 *T8, *T9, *T10; static int n8 = 0, n9 = 0, n10 = 0;
static void gen(int s, int k, u32 m) {
  int i;
  if (k == 8) T8[n8++] = m;
  if (k == 9) T9[n9++] = m;
  if (k == 10) { T10[n10++] = m; return; }
  for (i = s; i < 25; i++) { u32 m2 = m | (1u << i); if (k + 1 >= 3 && !red25(m2)) continue; gen(i + 1, k + 1, m2); }
}
static int cmpu32(const void *a, const void *b) { u32 x = *(const u32 *)a, y = *(const u32 *)b; return x < y ? -1 : (x > y); }
static int bsearch_u32(const u32 *arr, int n, u32 key) { int lo = 0, hi = n - 1; while (lo <= hi) { int mid = (lo + hi) / 2; if (arr[mid] == key) return mid; if (arr[mid] < key) lo = mid + 1; else hi = mid - 1; } return -1; }

typedef struct { u32 a, b, x; } Tri;
static int cmptri(const void *p, const void *q) { const Tri *s = (const Tri *)p, *t = (const Tri *)q;
  if (s->a != t->a) return s->a < t->a ? -1 : 1;
  if (s->b != t->b) return s->b < t->b ? -1 : 1;
  if (s->x != t->x) return s->x < t->x ? -1 : 1;
  return 0; }
static int cmptri_x(const void *p, const void *q) { const Tri *s = (const Tri *)p, *t = (const Tri *)q;
  if (s->x != t->x) return s->x < t->x ? -1 : 1;
  if (s->a != t->a) return s->a < t->a ? -1 : 1;
  if (s->b != t->b) return s->b < t->b ? -1 : 1;
  return 0; }
static ll uniq_tri(Tri *L, ll n) { ll k, k2 = 0; for (k = 0; k < n; k++) if (k == 0 || cmptri(&L[k], &L[k - 1])) L[k2++] = L[k]; return k2; }
/* entries with a==A (B==ANY) or (a,b)==(A,B) in an array sorted by (a,b,x) */
#define ANY 0xFFFFFFFFu
static void range_ab(const Tri *L, ll nL, u32 A, u32 B, ll *lo_, ll *hi_) {
  ll lo = 0, hi = nL; u32 bb = (B == ANY) ? 0 : B;
  while (lo < hi) { ll mid = (lo + hi) / 2; if (L[mid].a < A || (L[mid].a == A && L[mid].b < bb)) lo = mid + 1; else hi = mid; }
  *lo_ = lo; hi = nL;
  { ll l2 = lo, h2 = nL;
    while (l2 < h2) { ll mid = (l2 + h2) / 2; int le = (B == ANY) ? (L[mid].a <= A) : (L[mid].a < A || (L[mid].a == A && L[mid].b <= B)); if (le) l2 = mid + 1; else h2 = mid; }
    *hi_ = l2; }
}
static void range_x(const Tri *L, ll nL, u32 X, ll *lo_, ll *hi_) {
  ll lo = 0, hi = nL;
  while (lo < hi) { ll mid = (lo + hi) / 2; if (L[mid].x < X) lo = mid + 1; else hi = mid; }
  *lo_ = lo; { ll l2 = lo, h2 = nL; while (l2 < h2) { ll mid = (l2 + h2) / 2; if (L[mid].x <= X) l2 = mid + 1; else h2 = mid; } *hi_ = l2; }
}

/* normalized search: L0 in Lz (contains 0, no antipodal pair), L1 in R (GL reps), L2 in T2, L2 & -L1 == 0;
   L0@layer0, L1@layer1, L2@layer2 reducible in C3 x F_5^2 */
typedef struct { u32 l0, l1, l2; } Hit;
static Hit *normsearch(const u32 *Lz, int nLz, const u32 *R, int nR, const u32 *T2, int nT2, int *nhits, ll *ntests, const char *label) {
  int i, j; ll np = 0, cap = 1 << 20;
  u32 *P1 = (u32 *)malloc(sizeof(u32) * cap), *P2 = (u32 *)malloc(sizeof(u32) * cap);
  for (i = 0; i < nR; i++) { u32 nl = negm(R[i]); for (j = 0; j < nT2; j++) if (!(T2[j] & nl)) {
      if (np == cap) { cap *= 2; P1 = (u32 *)realloc(P1, sizeof(u32) * cap); P2 = (u32 *)realloc(P2, sizeof(u32) * cap); }
      P1[np] = R[i]; P2[np] = T2[j]; np++; } }
  if (QUICK && np > 2000) np = 2000;
  int hcap = 1 << 16; Hit *H = (Hit *)malloc(sizeof(Hit) * hcap); int nh = 0;
  ll tests = 0; int npi = (int)np; int k;
  #pragma omp parallel for schedule(dynamic, 8) reduction(+:tests)
  for (k = 0; k < npi; k++) {
    int U[32], n, z, q2;
    for (z = 0; z < nLz; z++) {
      n = 0;
      for (q2 = 0; q2 < 25; q2++) if (Lz[z] >> q2 & 1) U[n++] = q2;
      for (q2 = 0; q2 < 25; q2++) if (P1[k] >> q2 & 1) U[n++] = 25 + q2;
      for (q2 = 0; q2 < 25; q2++) if (P2[k] >> q2 & 1) U[n++] = 50 + q2;
      tests++;
      if (is_red(U, n, MID75, 75)) {
        #pragma omp critical
        { if (nh == hcap) { hcap *= 2; H = (Hit *)realloc(H, sizeof(Hit) * hcap); } H[nh].l0 = Lz[z]; H[nh].l1 = P1[k]; H[nh].l2 = P2[k]; nh++; }
      }
    }
  }
  printf("  %s: (L1,L2) pairs %lld, tests %lld, normalized hits %d\n", label, np, tests, nh); fflush(stdout);
  free(P1); free(P2); *nhits = nh; *ntests = tests; return H;
}

static int P225(int sx, int sy, int v) { return 25 * (sx + 3 * sy) + v; }
static int addrow(int *U, int n, int sx, int sy, u32 m) { int p; for (p = 0; p < 25; p++) if (m >> p & 1) U[n++] = P225(sx, sy, p); return n; }
/* number of points x outside U (anywhere in Z_15^2) with U + {x} reducible */
static int ext_count(int *U, int n) {
  int inU[225], x, c = 0, i; memset(inU, 0, sizeof inU); for (i = 0; i < n; i++) inU[U[i]] = 1;
  for (x = 0; x < 225; x++) { if (inU[x]) continue; U[n] = x; if (is_red(U, n + 1, MID225, 225)) c++; }
  return c;
}
/* mask of points v in row (sx,sy) with U + {(s,v)} reducible */
static u32 ext_row(int *U, int n, int sx, int sy) { u32 E = 0; int p; for (p = 0; p < 25; p++) { U[n] = P225(sx, sy, p); if (is_red(U, n + 1, MID225, 225)) E |= 1u << p; } return E; }

int main(int argc, char **argv) {
  int a, b, c, d, p, i, g, w;
  if (argc > 1 && !strcmp(argv[1], "quick")) QUICK = 1;
  for (a = 0; a < 25; a++) { NEG25[a] = ((5 - a % 5) % 5) + 5 * ((5 - a / 5) % 5);
    for (b = 0; b < 25; b++) ADD25[a][b] = ((a % 5 + b % 5) % 5) + 5 * ((a / 5 + b / 5) % 5); }
  for (a = 0; a < 75; a++) for (b = 0; b < 75; b++) { int ta = a / 25, tb = b / 25, va = a % 25, vb = b % 25;
    int t = ((ta + tb) * 2) % 3; int vx = ((va % 5 + vb % 5) * 3) % 5, vy = ((va / 5 + vb / 5) * 3) % 5; MID75[a * 75 + b] = 25 * t + vx + 5 * vy; }
  for (a = 0; a < 225; a++) for (b = 0; b < 225; b++) { int sa = a / 25, sb = b / 25, va = a % 25, vb = b % 25;
    int sx = ((sa % 3 + sb % 3) * 2) % 3, sy = ((sa / 3 + sb / 3) * 2) % 3; int vx = ((va % 5 + vb % 5) * 3) % 5, vy = ((va / 5 + vb / 5) * 3) % 5;
    MID225[a * 225 + b] = 25 * (sx + 3 * sy) + vx + 5 * vy; }
  for (a = 0; a < 5; a++) for (b = 0; b < 5; b++) for (c = 0; c < 5; c++) for (d = 0; d < 5; d++) if (((a * d - b * c) % 5 + 5) % 5) {
    for (p = 0; p < 25; p++) { int x = p % 5, y = p / 5; GMAPPT[NG][p] = (unsigned char)(((a * x + b * y) % 5) + 5 * ((c * x + d * y) % 5)); }
    NG++; }
  for (g = 0; g < NG; g++) for (c = 0; c < 5; c++) for (i = 0; i < 32; i++) { u32 r = 0; for (p = 0; p < 5; p++) if (i >> p & 1) r |= 1u << GMAPPT[g][5 * c + p]; GTAB[g][c][i] = r; }
  for (w = 0; w < 25; w++) for (c = 0; c < 5; c++) for (i = 0; i < 32; i++) { u32 r = 0; for (p = 0; p < 5; p++) if (i >> p & 1) r |= 1u << ADD25[5 * c + p][w]; TTAB[w][c][i] = r; }

  /* catalogues of F_5^2 */
  T8 = (u32 *)malloc(sizeof(u32) * 500000); T9 = (u32 *)malloc(sizeof(u32) * 400000); T10 = (u32 *)malloc(sizeof(u32) * 100000);
  gen(0, 0, 0);
  qsort(T8, n8, sizeof(u32), cmpu32); qsort(T9, n9, sizeof(u32), cmpu32); qsort(T10, n10, sizeof(u32), cmpu32);
  printf("reducible subsets of F5^2: size 8: %d (Astra 421,500), 9: %d (313,500), 10: %d (88,000)\n", n8, n9, n10);
  u32 *Z8 = (u32 *)malloc(sizeof(u32) * n8), *Z9 = (u32 *)malloc(sizeof(u32) * n9), *Z10 = (u32 *)malloc(sizeof(u32) * n10); int nz8 = 0, nz9 = 0, nz10 = 0;
  for (i = 0; i < n8; i++) { u32 m = T8[i]; if ((m & 1) && !(m & negm(m) & ~1u)) Z8[nz8++] = m; }
  for (i = 0; i < n9; i++) { u32 m = T9[i]; if ((m & 1) && !(m & negm(m) & ~1u)) Z9[nz9++] = m; }
  for (i = 0; i < n10; i++) { u32 m = T10[i]; if ((m & 1) && !(m & negm(m) & ~1u)) Z10[nz10++] = m; }
  printf("containing 0, no antipodal pair: 8: %d (57,360), 9: %d (35,160), 10: %d (6,640)\n", nz8, nz9, nz10);
  u32 *R9 = (u32 *)malloc(sizeof(u32) * n9), *R10 = (u32 *)malloc(sizeof(u32) * n10); int nr9 = 0, nr10 = 0;
  for (i = 0; i < n9; i++) { u32 m = T9[i], best = m; for (g = 0; g < NG; g++) { u32 im = gmap(g, m); if (im < best) best = im; } if (best == m) R9[nr9++] = m; }
  for (i = 0; i < n10; i++) { u32 m = T10[i], best = m; for (g = 0; g < NG; g++) { u32 im = gmap(g, m); if (im < best) best = im; } if (best == m) R10[nr10++] = m; }
  printf("GL(2,5) representatives: 9: %d (699), 10: %d (189)\n", nr9, nr10);
  /* AGL(2,5) representatives of 10-sets (first element of each orbit in sorted order) */
  u32 AREP[64]; int nar = 0;
  { unsigned char *seen = (unsigned char *)calloc(1u << 22, 1);   /* bitmap over 2^25 masks */
    for (i = 0; i < n10; i++) { u32 m = T10[i]; if (seen[m >> 3] >> (m & 7) & 1) continue; AREP[nar++] = m;
      for (g = 0; g < NG; g++) for (w = 0; w < 25; w++) { u32 im = tmap(w, gmap(g, m)); seen[im >> 3] |= (unsigned char)(1u << (im & 7)); } }
    free(seen); }
  qsort(AREP, nar, sizeof(u32), cmpu32);
  printf("AGL(2,5) orbits of reducible 10-sets: %d (Astra: 9 central ten-mask types)\n", nar); fflush(stdout);

  /* ---------- (10,10,9) lines, standard orientation (A@0, B@1, X9@2) ---------- */
  int nh1, nh2; ll t1, t2;
  printf("(10,10,9) lines:\n");
  Hit *h109a = normsearch(Z10, nz10, R10, nr10, T9, n9, &nh1, &t1, "first deletion in a 10-layer");
  Hit *h109b = normsearch(Z9, nz9, R10, nr10, T10, n10, &nh2, &t2, "first deletion in the 9-layer");
  int nanch = 2 * (nh1 + nh2); Tri *anch = (Tri *)malloc(sizeof(Tri) * nanch); int na = 0;
  for (i = 0; i < nh1; i++) { Tri t0 = { h109a[i].l0, h109a[i].l1, h109a[i].l2 }, t1_ = { h109a[i].l1, h109a[i].l0, h109a[i].l2 }; anch[na++] = t0; anch[na++] = t1_; }
  for (i = 0; i < nh2; i++) { Tri t0 = { h109b[i].l1, h109b[i].l2, h109b[i].l0 }, t1_ = { h109b[i].l2, h109b[i].l1, h109b[i].l0 }; anch[na++] = t0; anch[na++] = t1_; }
  ll nL9 = (ll)na * 12000; Tri *L9 = (Tri *)malloc(sizeof(Tri) * nL9); nL9 = 0;
  for (i = 0; i < na; i++) for (g = 0; g < NG; g++) { u32 A = gmap(g, anch[i].a), B = gmap(g, anch[i].b), X = gmap(g, anch[i].x);
      for (w = 0; w < 25; w++) { L9[nL9].a = tmap(w, A); L9[nL9].b = tmap(w, B); L9[nL9].x = tmap(w, X); nL9++; } }
  qsort(L9, nL9, sizeof(Tri), cmptri); nL9 = uniq_tri(L9, nL9);
  Tri *L9x = (Tri *)malloc(sizeof(Tri) * nL9); memcpy(L9x, L9, sizeof(Tri) * nL9); qsort(L9x, nL9, sizeof(Tri), cmptri_x);
  printf("  labelled (10,10,9) lines: %lld (1,656,000 in the full run); anchors: %d\n", nL9, na); fflush(stdout);
  /* the 10-masks used by anchors */
  u32 *SAB = (u32 *)malloc(sizeof(u32) * 2 * na); int nsab = 0;
  for (i = 0; i < na; i++) { SAB[nsab++] = anch[i].a; SAB[nsab++] = anch[i].b; }
  qsort(SAB, nsab, sizeof(u32), cmpu32); { int k2 = 0; for (i = 0; i < nsab; i++) if (i == 0 || SAB[i] != SAB[i - 1]) SAB[k2++] = SAB[i]; nsab = k2; }

  /* ---------- (10,10,8) lines (A@0, B@1, X8@2), kept only for first layer in SAB ---------- */
  printf("(10,10,8) lines:\n");
  int nh3, nh4; ll t3, t4;
  Hit *h108a = normsearch(Z10, nz10, R10, nr10, T8, n8, &nh3, &t3, "first deletion in a 10-layer");
  Hit *h108b = normsearch(Z8, nz8, R10, nr10, T10, n10, &nh4, &t4, "first deletion in the 8-layer");
  printf("  normalized records: %d (Astra 3,797)\n", nh3 + nh4);
  ll cap8 = 1 << 20, nL8 = 0; Tri *L8 = (Tri *)malloc(sizeof(Tri) * cap8);
  for (i = 0; i < nh3 + nh4; i++) {
    Tri base[2];
    if (i < nh3) { Hit h = h108a[i]; Tri x0 = { h.l0, h.l1, h.l2 }, x1 = { h.l1, h.l0, h.l2 }; base[0] = x0; base[1] = x1; }
    else { Hit h = h108b[i - nh3]; Tri x0 = { h.l1, h.l2, h.l0 }, x1 = { h.l2, h.l1, h.l0 }; base[0] = x0; base[1] = x1; }
    for (int s = 0; s < 2; s++) for (g = 0; g < NG; g++) { u32 A = gmap(g, base[s].a);
      for (w = 0; w < 25; w++) { u32 A2 = tmap(w, A); if (bsearch_u32(SAB, nsab, A2) < 0) continue;
        if (nL8 == cap8) { cap8 *= 2; L8 = (Tri *)realloc(L8, sizeof(Tri) * cap8); }
        L8[nL8].a = A2; L8[nL8].b = tmap(w, gmap(g, base[s].b)); L8[nL8].x = tmap(w, gmap(g, base[s].x)); nL8++; } } }
  qsort(L8, nL8, sizeof(Tri), cmptri); nL8 = uniq_tri(L8, nL8);
  printf("  labelled (10,10,8) lines with first layer among the %d anchor masks: %lld\n", nsab, nL8); fflush(stdout);

  /* ---------- (10,9,9) lines with the 10-layer at 0 equal to an AGL representative ---------- */
  printf("(10,9,9) lines:\n");
  int nh5, nh6; ll t5, t6;
  Hit *h1099a = normsearch(Z10, nz10, R9, nr9, T9, n9, &nh5, &t5, "first deletion in the 10-layer");
  Hit *h1099b = normsearch(Z9, nz9, R10, nr10, T9, n9, &nh6, &t6, "first deletion in a 9-layer");
  printf("  normalized records: %d (Astra 14,761)\n", nh5 + nh6);
  ll capc = 1 << 20, nLC = 0; Tri *LC = (Tri *)malloc(sizeof(Tri) * capc);   /* a = rep index, b = Y, x = Z */
  for (i = 0; i < nh5 + nh6; i++) {
    Tri base[2];   /* (C10; Y, Z) */
    if (i < nh5) { Hit h = h1099a[i]; Tri x0 = { h.l0, h.l1, h.l2 }, x1 = { h.l0, h.l2, h.l1 }; base[0] = x0; base[1] = x1; }
    else { Hit h = h1099b[i - nh5]; Tri x0 = { h.l1, h.l0, h.l2 }, x1 = { h.l1, h.l2, h.l0 }; base[0] = x0; base[1] = x1; }
    for (int s = 0; s < 2; s++) for (g = 0; g < NG; g++) { u32 C = gmap(g, base[s].a);
      for (w = 0; w < 25; w++) { u32 C2 = tmap(w, C); int r = bsearch_u32(AREP, nar, C2); if (r < 0) continue;
        if (nLC == capc) { capc *= 2; LC = (Tri *)realloc(LC, sizeof(Tri) * capc); }
        LC[nLC].a = (u32)r; LC[nLC].b = tmap(w, gmap(g, base[s].b)); LC[nLC].x = tmap(w, gmap(g, base[s].x)); nLC++; } } }
  qsort(LC, nLC, sizeof(Tri), cmptri); nLC = uniq_tri(LC, nLC);
  printf("  labelled (10,9,9) lines with the 10-layer an AGL representative: %lld\n", nLC); fflush(stdout);

  /* sample re-tests of the catalogues */
  { ll bad = 0, k, step; int U[32], n;
    step = nL8 / 1000 + 1; for (k = 0; k < nL8; k += step) { n = 0; for (p = 0; p < 25; p++) if (L8[k].a >> p & 1) U[n++] = p; for (p = 0; p < 25; p++) if (L8[k].b >> p & 1) U[n++] = 25 + p; for (p = 0; p < 25; p++) if (L8[k].x >> p & 1) U[n++] = 50 + p; if (n != 28 || !is_red(U, n, MID75, 75)) bad++; }
    step = nLC / 1000 + 1; for (k = 0; k < nLC; k += step) { u32 C = AREP[LC[k].a]; n = 0; for (p = 0; p < 25; p++) if (C >> p & 1) U[n++] = p; for (p = 0; p < 25; p++) if (LC[k].b >> p & 1) U[n++] = 25 + p; for (p = 0; p < 25; p++) if (LC[k].x >> p & 1) U[n++] = 50 + p; if (n != 28 || !is_red(U, n, MID75, 75)) bad++; }
    printf("sample re-tests of catalogue entries: %lld bad\n", bad); fflush(stdout); }

  /* ---------- Case II: star.  Centre C@(0,0); pairs (Y1@(1,0), Z1@(2,0)), (Y2@(0,1), Z2@(0,2)), (Y3@(1,1), Z3@(2,2)).
     The stabilizer of the three directions in GL(2,3) permutes them (all of S3), flipping orientations as needed, and it does
     not touch the F_5^2 masks; so with label(pair) = min over its two orientations, we may assume label1 <= label2 <= label3,
     while each pair still runs over both orientations.  Single-point extension masks prune pairs 2 and 3.            ---------- */
  ll st2 = 0, st2s = 0, st3 = 0, st3s = 0; int stmax = -1;
  for (int r = 0; r < nar; r++) {
    ll lo, hi; { ll l = 0, h = nLC; while (l < h) { ll m = (l + h) / 2; if (LC[m].a < (u32)r) l = m + 1; else h = m; } lo = l; h = nLC; while (l < h) { ll m = (l + h) / 2; if (LC[m].a <= (u32)r) l = m + 1; else h = m; } hi = l; }
    int cnt = (int)(hi - lo); u32 C = AREP[r];
    if (QUICK && cnt > 300) cnt = 300;
    unsigned long long *lab = (unsigned long long *)malloc(sizeof(unsigned long long) * (cnt + 1));
    for (int k = 0; k < cnt; k++) { unsigned long long k1 = ((unsigned long long)LC[lo + k].b << 25) | LC[lo + k].x, k2 = ((unsigned long long)LC[lo + k].x << 25) | LC[lo + k].b; lab[k] = k1 < k2 ? k1 : k2; }
    ll a2 = 0, a2s = 0, a3 = 0, a3s = 0; int amax = -1, i1;
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:a2, a2s, a3, a3s)
    for (i1 = 0; i1 < cnt; i1++) {
      int U[96], n0, n, i2, i3, k, localmax = -1, nc3 = 0;
      int *cand3 = (int *)malloc(sizeof(int) * (cnt + 1));
      n0 = addrow(U, 0, 0, 0, C); n0 = addrow(U, n0, 1, 0, LC[lo + i1].b); n0 = addrow(U, n0, 2, 0, LC[lo + i1].x);
      u32 E01 = ext_row(U, n0, 0, 1), E02 = ext_row(U, n0, 0, 2), E11 = ext_row(U, n0, 1, 1), E22 = ext_row(U, n0, 2, 2);
      for (k = 0; k < cnt; k++) { if (lab[k] < lab[i1]) continue; if ((LC[lo + k].b & E11) == LC[lo + k].b && (LC[lo + k].x & E22) == LC[lo + k].x) cand3[nc3++] = k; }
      if (nc3 > 0) for (i2 = 0; i2 < cnt; i2++) {
        u32 Y2 = LC[lo + i2].b, Z2 = LC[lo + i2].x;
        if (lab[i2] < lab[i1]) continue;
        if ((Y2 & E01) != Y2 || (Z2 & E02) != Z2) continue;
        n = addrow(U, n0, 0, 1, Y2); n = addrow(U, n, 0, 2, Z2);
        a2++;
        if (!is_red(U, n, MID225, 225)) continue;
        a2s++;
        { u32 F11 = 0, F22 = 0; int need = 0;
          for (k = 0; k < nc3; k++) if (lab[cand3[k]] >= lab[i2]) { need = 1; break; }
          if (!need) continue;
          F11 = ext_row(U, n, 1, 1); F22 = ext_row(U, n, 2, 2);
          if (popc(F11) < 9 || popc(F22) < 9) continue;
          for (k = 0; k < nc3; k++) {
            int n3; i3 = cand3[k];
            u32 Y3 = LC[lo + i3].b, Z3 = LC[lo + i3].x;
            if (lab[i3] < lab[i2]) continue;
            if ((Y3 & F11) != Y3 || (Z3 & F22) != Z3) continue;
            n3 = addrow(U, n, 1, 1, Y3); n3 = addrow(U, n3, 2, 2, Z3);
            a3++;
            if (!is_red(U, n3, MID225, 225)) continue;
            a3s++; { int e = ext_count(U, n3); if (e > localmax) localmax = e; }
          } }
      }
      free(cand3);
      #pragma omp critical
      { if (localmax > amax) amax = localmax; }
    }
    free(lab);
    printf("  star centre type %d: %d lines through the centre; pair-2 trials %lld, reducible %lld; pair-3 trials %lld, reducible 64-point stars %lld, max single-point extensions %d\n",
           r, (int)(hi - lo), a2, a2s, a3, a3s, amax); fflush(stdout);
    st2 += a2; st2s += a2s; st3 += a3; st3s += a3s; if (amax > stmax) stmax = amax;
  }
  printf("Case II (star): pair-2 trials %lld (%lld reducible), pair-3 trials %lld, reducible 64-point stars %lld, largest single-point extension count %d -> largest reducible superset <= %d\n",
         st2, st2s, st3, st3s, stmax, stmax < 0 ? 0 : 64 + stmax); fflush(stdout);

  /* ---------- Case III: triangle A@(0,0) B@(1,0) C@(0,1); (A,B,P9)@(2,0) in L109 (anchors), (A,C,Q8)@(0,2), (B,C,R8)@(2,2) in L108;
                 plus a 9-row at one of (1,1),(1,2),(2,1) ---------- */
  ll tj = 0, tjs = 0, te = 0, tes = 0; int tmax = -1;
  {
    int nai = QUICK ? (na < 8 ? na : 8) : na; int ia;
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:tj, tjs, te, tes)
    for (ia = 0; ia < nai; ia++) {
      u32 A = anch[ia].a, B = anch[ia].b, P = anch[ia].x; ll lo, hi, e, f; int localmax = -1;
      range_ab(L8, nL8, A, ANY, &lo, &hi);
      for (e = lo; e < hi; e++) {
        u32 C = L8[e].b, Q = L8[e].x; ll lo2, hi2; range_ab(L8, nL8, B, C, &lo2, &hi2);
        for (f = lo2; f < hi2; f++) {
          u32 R = L8[f].x; int U[100], n = 0, qq;
          n = addrow(U, n, 0, 0, A); n = addrow(U, n, 1, 0, B); n = addrow(U, n, 0, 1, C);
          n = addrow(U, n, 2, 0, P); n = addrow(U, n, 0, 2, Q); n = addrow(U, n, 2, 2, R);
          tj++;
          if (!is_red(U, n, MID225, 225)) continue;
          tjs++;
          { int qs[3][2] = { {1,1}, {1,2}, {2,1} };
            for (qq = 0; qq < 3; qq++) {
              u32 E = ext_row(U, n, qs[qq][0], qs[qq][1]); int t9;
              if (popc(E) < 9) continue;
              for (t9 = 0; t9 < n9; t9++) { int n2; if ((T9[t9] & E) != T9[t9]) continue; n2 = addrow(U, n, qs[qq][0], qs[qq][1], T9[t9]); te++;
                if (is_red(U, n2, MID225, 225)) { int ec; tes++; ec = ext_count(U, n2); if (ec > localmax) localmax = ec; } }
            } }
        }
      }
      #pragma omp critical
      { if (localmax > tmax) tmax = localmax; }
    }
  }
  printf("Case III (triangle with reduced sides): joins %lld, reducible 55-point triangles %lld, 9-row trials %lld, reducible 64-point sets %lld, largest single-point extension count %d -> largest reducible superset <= %d\n",
         tj, tjs, te, tes, tmax, tmax < 0 ? 0 : 64 + tmax); fflush(stdout);

  /* ---------- Case IV: A=(0,0) B=(1,0) D=(0,1) E=(1,1); lines DA={(0,0),(0,1),(0,2)}, AB={(0,0),(1,0),(2,0)}, BE={(1,0),(1,1),(1,2)}
                 each a (10,10,9) line.  Rows: rA, rB, rD, rE, r02, r20, r12. ---------- */
  ll pj = 0, ps = 0;
  {
    /* patterns: which point carries the 9 on DA (0:D 1:A 2:(0,2)), AB (0:A 1:B 2:(2,0)), BE (0:B 1:E 2:(1,2)); consistency on A and B */
    for (int nineDA = 0; nineDA < 3; nineDA++) for (int nineAB = 0; nineAB < 3; nineAB++) for (int nineBE = 0; nineBE < 3; nineBE++) {
      int A9 = (nineDA == 1), A9b = (nineAB == 0), B9 = (nineAB == 1), B9b = (nineBE == 0);
      if (A9 != A9b || B9 != B9b) continue;
      ll pjj = 0, pss = 0;
      for (int ia = 0; ia < na; ia++) {
        /* AB line in parametrization (A, B, (2,0)); L109 triple order by position of the 9 */
        u32 rA, rB, r20;
        if (nineAB == 2) { rA = anch[ia].a; rB = anch[ia].b; r20 = anch[ia].x; }          /* (rA, rB, r20) */
        else if (nineAB == 0) { rB = anch[ia].a; r20 = anch[ia].b; rA = anch[ia].x; }     /* (rB, r20, rA) */
        else { r20 = anch[ia].a; rA = anch[ia].b; rB = anch[ia].x; }                      /* (r20, rA, rB) */
        /* DA line, parametrization (A, D, (0,2)) */
        Tri *Ld; ll lo, hi;
        if (nineDA == 1) { Ld = L9x; range_x(L9x, nL9, rA, &lo, &hi); }   /* (rD, r02, rA): rA in slot x */
        else { Ld = L9; range_ab(L9, nL9, rA, ANY, &lo, &hi); }           /* 9 at (0,2): (rA, rD, r02); 9 at D: (r02, rA, rD) ~ (rA, r02, rD) */
        for (ll e = lo; e < hi; e++) {
          u32 rD, r02;
          if (nineDA == 1) { rD = Ld[e].a; r02 = Ld[e].b; }
          else if (nineDA == 2) { rD = Ld[e].b; r02 = Ld[e].x; }
          else { r02 = Ld[e].b; rD = Ld[e].x; }
          /* BE line, parametrization (B, E, (1,2)) */
          Tri *Lb; ll lo2, hi2;
          if (nineBE == 0) { Lb = L9x; range_x(L9x, nL9, rB, &lo2, &hi2); }   /* (rE, r12, rB) */
          else { Lb = L9; range_ab(L9, nL9, rB, ANY, &lo2, &hi2); }          /* 9 at (1,2): (rB, rE, r12); 9 at E: (r12, rB, rE) ~ (rB, r12, rE) */
          for (ll f = lo2; f < hi2; f++) {
            u32 rE, r12; int U[100], n = 0;
            if (nineBE == 0) { rE = Lb[f].a; r12 = Lb[f].b; }
            else if (nineBE == 2) { rE = Lb[f].b; r12 = Lb[f].x; }
            else { r12 = Lb[f].b; rE = Lb[f].x; }
            n = addrow(U, n, 0, 0, rA); n = addrow(U, n, 1, 0, rB); n = addrow(U, n, 0, 1, rD); n = addrow(U, n, 1, 1, rE);
            n = addrow(U, n, 0, 2, r02); n = addrow(U, n, 2, 0, r20); n = addrow(U, n, 1, 2, r12);
            pjj++; if (is_red(U, n, MID225, 225)) pss++;
          }
        }
      }
      printf("  parallelogram pattern (9 on DA:%d AB:%d BE:%d): joins %lld, reducible %lld\n", nineDA, nineAB, nineBE, pjj, pss); fflush(stdout);
      pj += pjj; ps += pss;
    }
  }
  printf("Case IV (parallelogram): joins %lld, reducible configurations %lld\n", pj, ps);
  int ok = (stmax < 18) && (tmax < 18) && (ps == 0);
  printf("%s\n", QUICK ? "QUICK MODE - partial run, no conclusion" : (ok ? "RESULT: cases II-IV excluded; with case I and the coverage check, no reducible 82-point set exists, so M(15,2) <= 81"
                                                                         : "RESULT: exclusion of 82 NOT established by this run"));
  return 0;
}
