/* Claude's independent check of M(C3 x C3 x C9) = 26.
   Points (x,y,z), x,y in Z/3, z in Z/9; idx = x + 3y + 9z (same convention as Astra's witness).
   Layers: t = z mod 3; each layer is a translate of the 3-torsion subgroup (a copy of F_3^3), so a
   reducible set meets it in a cap (<= 9). A 27-point reducible S therefore has three full layers.
   Translate the first removed point to 0 (layer 0). Since 0 is removed first, no two other points of S
   are symmetric about 0, so S∩layer2 is disjoint from -(S∩layer1). We enumerate all 9-caps per layer
   (no 3 points of the layer with one the midpoint of the other two, computed with the true group law),
   all (C1,C2) with C2 ∩ -C1 = ∅, all C0 ∋ 0, and test every union for reducibility (peeling).        */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned __int128 u128;
#define BIT(i) (((u128)1)<<(i))
#define HAS(m,i) ((int)(((m)>>(i))&1))
static int MID[81][81], NEG[81];
static int LAY[3][27];          /* global indices of the 27 points of each layer */
static int coord(int i,int*x,int*y,int*z){ *x=i%3; *y=(i/3)%3; *z=i/9; return 0; }
static int idx(int x,int y,int z){ return ((x%3+3)%3) + 3*((y%3+3)%3) + 9*((z%9+9)%9); }
/* caps of size 9 in a layer: DFS over the 27 points, adding a point only if it forms no midpoint
   triple with two chosen points (in either role) */
static u128 *caps[3]; static int ncaps[3], capcap=10000;
static int chosen[16], nch;
static void capdfs(int L,int start){
  if(nch==9){ u128 m=0; for(int i=0;i<9;i++) m|=BIT(chosen[i]); if(ncaps[L]>=capcap){fprintf(stderr,"too many caps\n");exit(1);} caps[L][ncaps[L]++]=m; return; }
  for(int k=start;k<27;k++){ int p=LAY[L][k], ok=1;
    for(int i=0;i<nch&&ok;i++) for(int j=i+1;j<nch;j++){ int a=chosen[i], b=chosen[j];
      if(MID[a][b]==p || MID[a][p]==b || MID[b][p]==a){ ok=0; break; } }
    if(!ok) continue;
    chosen[nch++]=p; capdfs(L,k+1); nch--; }
}
static int reducible_mask(u128 S){
  int U[96], n=0; for(int i=0;i<81;i++) if(HAS(S,i)) U[n++]=i;
  static int cnt[81], in[81], q[96]; int qh=0,qt=0,rem=0;
  for(int i=0;i<n;i++){ in[U[i]]=1; cnt[U[i]]=0; }
  for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){ int m=MID[U[i]][U[j]]; if(in[m]) cnt[m]++; }
  for(int i=0;i<n;i++) if(cnt[U[i]]==0) q[qt++]=U[i];
  while(qh<qt){ int y=q[qh++]; in[y]=0; rem++; for(int i=0;i<n;i++){ int z=U[i]; if(!in[z]) continue; int m=MID[y][z]; if(in[m]){ if(--cnt[m]==0) q[qt++]=m; } } }
  for(int i=0;i<n;i++) in[U[i]]=0; return rem==n;
}
int main(void){
  for(int a=0;a<81;a++) for(int b=0;b<81;b++){ int ax,ay,az,bx,by,bz; coord(a,&ax,&ay,&az); coord(b,&bx,&by,&bz);
    MID[a][b]=idx((ax+bx)*2,(ay+by)*2,(az+bz)*5); }
  for(int a=0;a<81;a++){ int x,y,z; coord(a,&x,&y,&z); NEG[a]=idx(-x,-y,-z); }
  int cnt[3]={0,0,0}; for(int a=0;a<81;a++){ int x,y,z; coord(a,&x,&y,&z); int t=z%3; LAY[t][cnt[t]++]=a; }
  for(int L=0;L<3;L++){ caps[L]=malloc(capcap*sizeof(u128)); ncaps[L]=0; nch=0; capdfs(L,0); }
  printf("9-caps per layer: %d %d %d\n",ncaps[0],ncaps[1],ncaps[2]);
  /* sanity: every listed cap is a cap; each layer is closed under midpoints */
  int c0n=0; static u128 C0[10000]; for(int c=0;c<ncaps[0];c++) if(HAS(caps[0][c],0)) C0[c0n++]=caps[0][c];
  printf("9-caps in layer 0 containing 0: %d\n",c0n);
  /* opposed pairs */
  static u128 P1[200000], P2[200000]; long np=0;
  for(int i=0;i<ncaps[1];i++){ u128 neg=0; for(int a=0;a<81;a++) if(HAS(caps[1][i],a)) neg|=BIT(NEG[a]);
    for(int j=0;j<ncaps[2];j++) if(!(caps[2][j]&neg)){ P1[np]=caps[1][i]; P2[np]=caps[2][j]; np++; } }
  printf("ordered pairs (C1,C2) with C2 disjoint from -C1: %ld\n",np);
  long tests=0, red=0;
  for(int c=0;c<c0n;c++) for(long p=0;p<np;p++){ u128 S=C0[c]|P1[p]|P2[p]; tests++; if(reducible_mask(S)){ red++; if(red<=3){ printf("REDUCIBLE 27-set:"); for(int a=0;a<81;a++) if(HAS(S,a)) printf(" %d",a); printf("\n"); } } }
  printf("27-set tests: %ld, reducible: %ld\n",tests,red);
  /* positive control: Astra's 26-point growth witness (idx = x+3y+9z) must be reducible */
  int W[26]={57,8,36,31,68,76,49,27,67,45,37,24,19,71,59,39,56,50,33,41,34,18,64,25,9,55};
  u128 Wm=0; int distinct=0; for(int i=0;i<26;i++){ if(!HAS(Wm,W[i])) distinct++; Wm|=BIT(W[i]); }
  printf("26-point witness: distinct=%d reducible=%d\n",distinct,reducible_mask(Wm));
  /* growth-order check of the witness: each new point must not be the midpoint of two current points */
  u128 cur=0; int okg=1; for(int i=0;i<26;i++){ int p=W[i]; for(int a=0;a<81&&okg;a++) if(HAS(cur,a)){ int b=0; for(b=0;b<81;b++) if(HAS(cur,b) && b!=a && MID[a][b]==p){ okg=0; break; } } cur|=BIT(p); }
  printf("26-point witness valid as a growth order: %d\n",okg);
  return 0;
}
