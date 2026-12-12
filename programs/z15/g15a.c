/* g15a.c - Claude's independent check that Z_15^2 has no reducible 84-point set (M(15,2) <= 83).
   Written from the mathematical description only; no code from GPT-6.3 Astra was used or run.

   Z_15^2 = F_3^2 x F_5^2.  Rows: the nine cosets of F_5^2, indexed by s in F_3^2, each a reducible
   subset of F_5^2 (<= 10 points).  A line {p,q,r} of F_3^2 lifts to a copy of C3 x F_5^2 via
   t -> p + t(q-p), so (row_p, row_q, row_r) must be a reducible 3-layer configuration.
   M(C3 x F_5^2) = 29 (checked separately) => the 10-rows form a cap.
   84 points => 3 tens + six 9s, or 4 tens + four 9s + one 8 => a "triangle" or a "4-cycle" (see notes).

   Steps:
   1. all reducible 9- and 10-subsets of F_5^2
   2. all (10,10,9) line configurations L109 = {(A,B,X): A@0, B@1, X@2 reducible in C3 x F_5^2}
      via first-removed-point normalization (GL(2,5) on the second layer), then full expansion
   3. triangle search + single-point extension test, 4-cycle search                                   */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef uint32_t u32;
static int MID75[75 * 75];
static int MID225[225 * 225];
static int NEG25[25], ADD25[25][25];
static int G[480][4], NG = 0;
static unsigned char GMAPPT[480][25];

/* safe wrapper: clears the membership marks for all N points first (N <= 225) */
static int is_red(const int *U, int n, const int *MID, int N) {
  int mark[225]; int i, j;
  int cnt[225], q[240]; int qh = 0, qt = 0, rem = 0;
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

static u32 gmap(int g, u32 m) { u32 r = 0; int p; for (p = 0; p < 25; p++) if (m >> p & 1) r |= 1u << GMAPPT[g][p]; return r; }
static u32 tmap(int w, u32 m) { u32 r = 0; int p; for (p = 0; p < 25; p++) if (m >> p & 1) r |= 1u << ADD25[p][w]; return r; }
static u32 negm(u32 m) { u32 r = 0; int p; for (p = 0; p < 25; p++) if (m >> p & 1) r |= 1u << NEG25[p]; return r; }
static int popc(u32 m) { int c = 0; while (m) { m &= m - 1; c++; } return c; }

static int red25(u32 m) { int U[25], n = 0, p; for (p = 0; p < 25; p++) if (m >> p & 1) U[n++] = p; return is_red(U, n, MID75, 75); }

static u32 *T9, *T10; static int n9 = 0, n10 = 0;
static void gen(int s, int k, u32 m) {
  int i;
  if (k == 9) { T9[n9++] = m; }
  if (k == 10) { T10[n10++] = m; return; }
  for (i = s; i < 25; i++) { u32 m2 = m | (1u << i); if (k + 1 >= 3 && !red25(m2)) continue; gen(i + 1, k + 1, m2); }
}
static int cmpu32(const void *a, const void *b) { u32 x = *(const u32 *)a, y = *(const u32 *)b; return x < y ? -1 : x > y; }
static int find_u32(const u32 *arr, int n, u32 key) { int lo = 0, hi = n - 1; while (lo <= hi) { int mid = (lo + hi) / 2; if (arr[mid] == key) return mid; if (arr[mid] < key) lo = mid + 1; else hi = mid - 1; } return -1; }

typedef struct { u32 a, b, x; } Tri;
static int cmptri(const void *p, const void *q) { const Tri *s = p, *t = q;
  if (s->a != t->a) return s->a < t->a ? -1 : 1; if (s->b != t->b) return s->b < t->b ? -1 : 1; if (s->x != t->x) return s->x < t->x ? -1 : 1; return 0; }

static Tri *L; static long nL = 0;
/* range of entries with a == A (and b == B if B != 0xFFFFFFFF) */
static void range(u32 A, u32 B, long *lo_, long *hi_) {
  long lo = 0, hi = nL; /* first index with (a,b) >= (A,B) */
  u32 bb = (B == 0xFFFFFFFFu) ? 0 : B;
  while (lo < hi) { long mid = (lo + hi) / 2; if (L[mid].a < A || (L[mid].a == A && L[mid].b < bb)) lo = mid + 1; else hi = mid; }
  *lo_ = lo; hi = nL; {
    long l2 = lo; long h2 = nL;
    while (l2 < h2) { long mid = (l2 + h2) / 2;
      int le = (B == 0xFFFFFFFFu) ? (L[mid].a <= A) : (L[mid].a < A || (L[mid].a == A && L[mid].b <= B));
      if (le) l2 = mid + 1; else h2 = mid; }
    *hi_ = l2; }
}

/* Z_15^2 point index: 25*(sx + 3 sy) + v */
static int P225(int sx, int sy, int v) { return 25 * (sx + 3 * sy) + v; }
static int addrow(int *U, int n, int sx, int sy, u32 m) { int p; for (p = 0; p < 25; p++) if (m >> p & 1) U[n++] = P225(sx, sy, p); return n; }

int main(int argc, char **argv) {
  int a, b, c, d, p, i, j;
  (void)argc; (void)argv;
  for (a = 0; a < 25; a++) { NEG25[a] = ((5 - a % 5) % 5) + 5 * ((5 - a / 5) % 5);
    for (b = 0; b < 25; b++) ADD25[a][b] = ((a % 5 + b % 5) % 5) + 5 * ((a / 5 + b / 5) % 5); }
  for (a = 0; a < 75; a++) for (b = 0; b < 75; b++) { int ta = a / 25, tb = b / 25, va = a % 25, vb = b % 25;
    int t = ((ta + tb) * 2) % 3; int vx = ((va % 5 + vb % 5) * 3) % 5, vy = ((va / 5 + vb / 5) * 3) % 5; MID75[a * 75 + b] = 25 * t + vx + 5 * vy; }
  for (a = 0; a < 225; a++) for (b = 0; b < 225; b++) { int sa = a / 25, sb = b / 25, va = a % 25, vb = b % 25;
    int sx = ((sa % 3 + sb % 3) * 2) % 3, sy = ((sa / 3 + sb / 3) * 2) % 3; int vx = ((va % 5 + vb % 5) * 3) % 5, vy = ((va / 5 + vb / 5) * 3) % 5;
    MID225[a * 225 + b] = 25 * (sx + 3 * sy) + vx + 5 * vy; }
  for (a = 0; a < 5; a++) for (b = 0; b < 5; b++) for (c = 0; c < 5; c++) for (d = 0; d < 5; d++) if (((a * d - b * c) % 5 + 5) % 5) {
    G[NG][0] = a; G[NG][1] = b; G[NG][2] = c; G[NG][3] = d;
    for (p = 0; p < 25; p++) { int x = p % 5, y = p / 5; GMAPPT[NG][p] = (unsigned char)(((a * x + b * y) % 5) + 5 * ((c * x + d * y) % 5)); }
    NG++; }
  /* step 1 */
  T9 = malloc(sizeof(u32) * 400000); T10 = malloc(sizeof(u32) * 100000);
  gen(0, 0, 0);
  qsort(T9, n9, sizeof(u32), cmpu32); qsort(T10, n10, sizeof(u32), cmpu32);
  printf("reducible subsets of F5^2: size 9: %d (Astra 313,500), size 10: %d (paper 88,000)\n", n9, n10);
  u32 *Z9 = malloc(sizeof(u32) * n9), *Z10 = malloc(sizeof(u32) * n10); int nz9 = 0, nz10 = 0;
  for (i = 0; i < n9; i++) { u32 m = T9[i]; if (!(m & 1)) continue; if (m & negm(m) & ~1u) continue; Z9[nz9++] = m; }
  for (i = 0; i < n10; i++) { u32 m = T10[i]; if (!(m & 1)) continue; if (m & negm(m) & ~1u) continue; Z10[nz10++] = m; }
  printf("containing 0 with no antipodal pair: size 9: %d (Astra 35,160), size 10: %d (6,640)\n", nz9, nz10);
  u32 *R10 = malloc(sizeof(u32) * n10); int nr10 = 0, nr9 = 0;
  for (i = 0; i < n10; i++) { u32 m = T10[i], best = m; int g; for (g = 0; g < NG; g++) { u32 im = gmap(g, m); if (im < best) best = im; } if (best == m) R10[nr10++] = m; }
  for (i = 0; i < n9; i++) { u32 m = T9[i], best = m; int g; for (g = 0; g < NG; g++) { u32 im = gmap(g, m); if (im < best) best = im; } if (best == m) nr9++; }
  printf("GL(2,5) orbit representatives: size 9: %d (Astra 699), size 10: %d (189)\n", nr9, nr10);
  fflush(stdout);

  /* step 2: normalized searches.  Case I: L0 in Z10, L1 in R10, L2 in T9, L2 & -L1 = 0.
                                   Case II: L0 in Z9, L1 in R10, L2 in T10, L2 & -L1 = 0. */
  typedef struct { u32 l0, l1, l2; int cs; } Hit;
  Hit *hits = malloc(sizeof(Hit) * 10000); int nh = 0;
  long tests1 = 0, tests2 = 0;
  for (int cs = 1; cs <= 2; cs++) {
    u32 *Lz = (cs == 1) ? Z10 : Z9; int nLz = (cs == 1) ? nz10 : nz9;
    u32 *T2 = (cs == 1) ? T9 : T10; int nT2 = (cs == 1) ? n9 : n10;
    /* list of (L1, L2) pairs */
    long np = 0; u32 *P1 = malloc(sizeof(u32) * 200000), *P2 = malloc(sizeof(u32) * 200000);
    for (i = 0; i < nr10; i++) { u32 nl1 = negm(R10[i]); for (j = 0; j < nT2; j++) if (!(T2[j] & nl1)) { P1[np] = R10[i]; P2[np] = T2[j]; np++; } }
    long tests = 0;
    #pragma omp parallel for schedule(dynamic, 16) reduction(+:tests)
    for (long k = 0; k < np; k++) {
      int U[30], n, z, q2;
      for (z = 0; z < nLz; z++) {
        n = 0;
        for (q2 = 0; q2 < 25; q2++) if (Lz[z] >> q2 & 1) U[n++] = q2;
        for (q2 = 0; q2 < 25; q2++) if (P1[k] >> q2 & 1) U[n++] = 25 + q2;
        for (q2 = 0; q2 < 25; q2++) if (P2[k] >> q2 & 1) U[n++] = 50 + q2;
        tests++;
        if (is_red(U, n, MID75, 75)) {
          #pragma omp critical
          { hits[nh].l0 = Lz[z]; hits[nh].l1 = P1[k]; hits[nh].l2 = P2[k]; hits[nh].cs = cs; nh++; }
        }
      }
    }
    if (cs == 1) tests1 = tests; else tests2 = tests;
    printf("case %s: (L1,L2) pairs %ld, tests %ld, hits so far %d\n", cs == 1 ? "I (10,10,9)" : "II (9,10,10)", np, tests, nh);
    fflush(stdout);
    free(P1); free(P2);
  }
  int h1 = 0; for (i = 0; i < nh; i++) if (hits[i].cs == 1) h1++;
  printf("normalized hits: case I %d (Astra 66 of 490,025,360), case II %d (Astra 16 of 124,466,400); tests %ld / %ld\n", h1, nh - h1, tests1, tests2);
  { FILE *f = fopen("hits.txt", "w"); for (i = 0; i < nh; i++) fprintf(f, "%d %u %u %u\n", hits[i].cs, hits[i].l0, hits[i].l1, hits[i].l2); fclose(f); }

  /* step 2b: expand to all labelled (A,B,X) with A@0, B@1, X@2 */
  L = malloc(sizeof(Tri) * (size_t)nh * 2 * 12000); nL = 0;
  for (i = 0; i < nh; i++) {
    u32 base[2][3];
    if (hits[i].cs == 1) { base[0][0] = hits[i].l0; base[0][1] = hits[i].l1; base[0][2] = hits[i].l2; base[1][0] = hits[i].l1; base[1][1] = hits[i].l0; base[1][2] = hits[i].l2; }
    else { base[0][0] = hits[i].l1; base[0][1] = hits[i].l2; base[0][2] = hits[i].l0; base[1][0] = hits[i].l2; base[1][1] = hits[i].l1; base[1][2] = hits[i].l0; }
    for (int s = 0; s < 2; s++) for (int g = 0; g < NG; g++) { u32 A = gmap(g, base[s][0]), B = gmap(g, base[s][1]), X = gmap(g, base[s][2]);
      for (int w = 0; w < 25; w++) { L[nL].a = tmap(w, A); L[nL].b = tmap(w, B); L[nL].x = tmap(w, X); nL++; } }
  }
  qsort(L, nL, sizeof(Tri), cmptri);
  { long k2 = 0; for (long k = 0; k < nL; k++) if (k == 0 || cmptri(&L[k], &L[k - 1])) L[k2++] = L[k]; nL = k2; }
  printf("labelled (10,10,9) line configurations: %ld (expected 4,968,000 / 3 = 1,656,000)\n", nL);
  /* sanity: re-test a sample of them directly */
  { long bad = 0, step = nL / 2000 + 1; for (long k = 0; k < nL; k += step) { int U[30], n = 0; n = 0;
      for (p = 0; p < 25; p++) if (L[k].a >> p & 1) U[n++] = p; for (p = 0; p < 25; p++) if (L[k].b >> p & 1) U[n++] = 25 + p; for (p = 0; p < 25; p++) if (L[k].x >> p & 1) U[n++] = 50 + p;
      if (n != 29 || !is_red(U, n, MID75, 75)) bad++; } printf("sample re-test of expanded configurations: %ld bad\n", bad); }
  fflush(stdout);

  /* canonical 69-row table (Astra's description): sort the two ten-masks, nine-mask last, minimize over AGL(2,5) */
  { Tri *rows = malloc(sizeof(Tri) * nh * 2); int nrw = 0;
    for (i = 0; i < nh; i++) for (int s = 0; s < 2; s++) {
      u32 A, B, X;
      if (hits[i].cs == 1) { A = hits[i].l0; B = hits[i].l1; X = hits[i].l2; } else { A = hits[i].l1; B = hits[i].l2; X = hits[i].l0; }
      if (s) { u32 t = A; A = B; B = t; }
      Tri best = { 0xFFFFFFFFu, 0xFFFFFFFFu, 0xFFFFFFFFu };
      for (int g = 0; g < NG; g++) for (int w = 0; w < 25; w++) { u32 a2 = tmap(w, gmap(g, A)), b2 = tmap(w, gmap(g, B)), x2 = tmap(w, gmap(g, X));
        Tri t; t.a = a2 < b2 ? a2 : b2; t.b = a2 < b2 ? b2 : a2; t.x = x2; if (cmptri(&t, &best) < 0) best = t; }
      rows[nrw++] = best; }
    qsort(rows, nrw, sizeof(Tri), cmptri); int k2 = 0; for (i = 0; i < nrw; i++) if (i == 0 || cmptri(&rows[i], &rows[i - 1])) rows[k2++] = rows[i];
    FILE *f = fopen("table69.txt", "w"); for (i = 0; i < k2; i++) fprintf(f, "%u %u %u\n", rows[i].a, rows[i].b, rows[i].x); fclose(f);
    printf("affine orbits of 29-point line configurations: %d (Astra 69); first row %u %u %u\n", k2, rows[0].a, rows[0].b, rows[0].x);
    free(rows); }
  fflush(stdout);

  /* step 3: triangle  A@(0,0) B@(1,0) C@(0,1)  P@(2,0) Q@(0,2) R@(2,2);  lines (A,B,P), (A,C,Q), (B,C,R).
     Anchors: every expanded base triple of every hit (covers each orbit).                          */
  long tri_joins = 0, tri_surv = 0, ext_tests = 0, ext_surv = 0; int maxext = 0;
  long cyc_joins = 0, cyc_surv = 0;
  FILE *fs = fopen("triangle_survivors.txt", "w");
  for (i = 0; i < nh; i++) for (int s = 0; s < 2; s++) {
    u32 A, B, P;
    if (hits[i].cs == 1) { A = hits[i].l0; B = hits[i].l1; P = hits[i].l2; } else { A = hits[i].l1; B = hits[i].l2; P = hits[i].l0; }
    if (s) { u32 t = A; A = B; B = t; }
    long lo, hi; range(A, 0xFFFFFFFFu, &lo, &hi);
    for (long e = lo; e < hi; e++) {
      u32 C = L[e].b, Q = L[e].x; long lo2, hi2; range(B, C, &lo2, &hi2);
      for (long f = lo2; f < hi2; f++) {
        u32 R = L[f].x; int U[96], n = 0;
        n = addrow(U, n, 0, 0, A); n = addrow(U, n, 1, 0, B); n = addrow(U, n, 0, 1, C);
        n = addrow(U, n, 2, 0, P); n = addrow(U, n, 0, 2, Q); n = addrow(U, n, 2, 2, R);
        tri_joins++;
        if (!is_red(U, n, MID225, 225)) continue;
        tri_surv++;
        fprintf(fs, "%u %u %u %u %u %u\n", A, B, C, P, Q, R);
        /* single-point extensions in the three empty rows (1,1),(1,2),(2,1) */
        int qs[3][2] = { {1,1}, {1,2}, {2,1} };
        for (int qq = 0; qq < 3; qq++) {
          u32 E = 0;
          for (p = 0; p < 25; p++) { U[n] = P225(qs[qq][0], qs[qq][1], p); if (is_red(U, n + 1, MID225, 225)) E |= 1u << p; }
          int ne = popc(E); if (ne > maxext) maxext = ne;
          if (ne < 9) continue;
          /* all reducible 9-subsets of E */
          for (int t9 = 0; t9 < n9; t9++) { if ((T9[t9] & E) != T9[t9]) continue; int n2 = addrow(U, n, qs[qq][0], qs[qq][1], T9[t9]); ext_tests++; if (is_red(U, n2, MID225, 225)) ext_surv++; }
        }
      }
    }
    /* 4-cycle: A@(0,0) B@(1,0) D@(1,1) C@(0,1); edge lines (A,B,P)@(2,0), (A,C,Q)@(0,2), (B,D,Xbd)@(1,2), (C,D,Xcd)@(2,1) */
    for (long e = lo; e < hi; e++) {
      u32 C = L[e].b, Q = L[e].x; long lb, hb; range(B, 0xFFFFFFFFu, &lb, &hb);
      for (long f = lb; f < hb; f++) {
        u32 D = L[f].b, Xbd = L[f].x; long lc, hc; range(C, D, &lc, &hc);
        for (long g2 = lc; g2 < hc; g2++) {
          u32 Xcd = L[g2].x; int U[80], n = 0;
          n = addrow(U, n, 0, 0, A); n = addrow(U, n, 1, 0, B); n = addrow(U, n, 1, 1, D); n = addrow(U, n, 0, 1, C);
          n = addrow(U, n, 2, 0, P); n = addrow(U, n, 0, 2, Q); n = addrow(U, n, 1, 2, Xbd); n = addrow(U, n, 2, 1, Xcd);
          cyc_joins++; if (is_red(U, n, MID225, 225)) cyc_surv++;
        }
      }
    }
  }
  fclose(fs);
  printf("triangle joins tested: %ld, reducible 57-point triangles: %ld\n", tri_joins, tri_surv);
  printf("largest number of single-point extensions in one empty row: %d; 9-row extension tests: %ld, reducible: %ld\n", maxext, ext_tests, ext_surv);
  printf("4-cycle joins tested: %ld, reducible 76-point 4-cycles: %ld\n", cyc_joins, cyc_surv);
  printf("%s\n", (ext_surv == 0 && cyc_surv == 0) ? "RESULT: no reducible 84-point set in Z_15^2, so M(15,2) <= 83" : "RESULT: exclusion of 84 NOT established");
  return 0;
}
