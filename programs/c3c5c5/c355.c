/* Claude's independent check that C3 x C5^2 (75 points) has no reducible 30-point subset.
   Layers a in C3, each a copy of F_5^2 (reducible => <= 10 points), so a 30-set has three 10-layers.
   Translate the first removed point to (0,0) in layer 0. Then no two other points are symmetric about
   it: X\{0} has no pair {u,-u}, and Z (layer 2) avoids -Y (layer 1).  X is taken up to GL(2,5)
   (the maps (a,v) -> (a,Av) fix (0,0) and every layer). Every union X+Y+Z is tested by peeling with
   the true group law of C3 x C5^2.                                                                   */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned __int128 u128;
#define BIT(i) (((u128)1)<<(i))
#define HAS(m,i) ((int)(((m)>>(i))&1))
static int MID[75][75];            /* point index = 25*a + 5*x + y  */
static int MID25[25][25], NEG25[25];
static int reducible_pts(const int*U,int n){
  static int cnt[75], in[75], q[80]; int qh=0,qt=0,rem=0;
  for(int i=0;i<n;i++){ in[U[i]]=1; cnt[U[i]]=0; }
  for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){ int m=MID[U[i]][U[j]]; if(in[m]) cnt[m]++; }
  for(int i=0;i<n;i++) if(cnt[U[i]]==0) q[qt++]=U[i];
  while(qh<qt){ int y=q[qh++]; in[y]=0; rem++; for(int i=0;i<n;i++){ int z=U[i]; if(!in[z]) continue; int m=MID[y][z]; if(in[m]){ if(--cnt[m]==0) q[qt++]=m; } } }
  for(int i=0;i<n;i++) in[U[i]]=0; return rem==n;
}
static int red25(unsigned m){ int U[25],n=0; for(int i=0;i<25;i++) if(m>>i&1) U[n++]=i;   /* layer 0 copy */
  return reducible_pts(U,n); }
static unsigned *T; static int nT=0;      /* all reducible 10-subsets of F_5^2 */
static void gen(int start,int k,unsigned m){
  if(k==10){ if(red25(m)) T[nT++]=m; return; }
  for(int i=start;i<=25-(10-k);i++){ unsigned m2=m|(1u<<i);
    if(k>=2 && !red25(m2)) continue;      /* heredity prune */
    gen(i+1,k+1,m2); }
}
int main(void){
  for(int a=0;a<75;a++) for(int b=0;b<75;b++){ int la=a/25, xa=(a/5)%5, ya=a%5, lb=b/25, xb=(b/5)%5, yb=b%5;
    MID[a][b]=25*(((la+lb)*2)%3) + 5*(((xa+xb)*3)%5) + ((ya+yb)*3)%5; }
  for(int a=0;a<25;a++){ NEG25[a]=5*((5-a/5)%5)+((5-a%5)%5); for(int b=0;b<25;b++) MID25[a][b]=MID[a][b]; }
  T=malloc(200000*sizeof(unsigned)); gen(0,0,0);
  printf("reducible 10-subsets of F_5^2: %d (published: 88000)\n",nT);
  /* X candidates: contain 0, no {u,-u} pair in X\{0} */
  static unsigned Xc[100000]; int nX=0;
  for(int i=0;i<nT;i++){ unsigned m=T[i]; if(!(m&1)) continue; int ok=1; for(int u=1;u<25;u++) if((m>>u&1)&&(m>>NEG25[u]&1)){ok=0;break;} if(ok) Xc[nX++]=m; }
  printf("10-sets containing 0 with no symmetric pair: %d\n",nX);
  /* GL(2,5) orbit representatives */
  int G[480][4], ng=0; for(int a=0;a<5;a++)for(int b=0;b<5;b++)for(int c=0;c<5;c++)for(int d=0;d<5;d++) if(((a*d-b*c)%5+5)%5){G[ng][0]=a;G[ng][1]=b;G[ng][2]=c;G[ng][3]=d;ng++;}
  static unsigned reps[2000]; int nr=0;
  static unsigned char seen[1<<25];      /* 32 MB flag table indexed by mask (bit set) */
  memset(seen,0,sizeof seen);
  for(int i=0;i<nX;i++){ unsigned m=Xc[i]; if(seen[m]) continue; reps[nr++]=m;
    for(int g=0;g<ng;g++){ unsigned im=0; for(int p=0;p<25;p++) if(m>>p&1){ int x=p/5,y=p%5; int nx=(G[g][0]*x+G[g][1]*y)%5, ny=(G[g][2]*x+G[g][3]*y)%5; im|=1u<<(5*nx+ny); } seen[im]=1; } }
  printf("GL(2,5) orbits of X: %d (|GL(2,5)| = %d)\n",nr,ng);
  /* compatible (Y,Z): Z avoids -Y */
  long npairs=0; static int *PY, *PZ; PY=malloc(sizeof(int)*60000000); PZ=malloc(sizeof(int)*60000000);
  for(int i=0;i<nT;i++){ unsigned negY=0; for(int p=0;p<25;p++) if(T[i]>>p&1) negY|=1u<<NEG25[p];
    for(int j=0;j<nT;j++) if(!(T[j]&negY)){ if(npairs>=60000000){fprintf(stderr,"pair overflow\n");return 1;} PY[npairs]=i; PZ[npairs]=j; npairs++; } }
  printf("compatible (Y,Z) pairs: %ld\n",npairs);
  long tests=0, hits=0;
  for(int r=0;r<nr;r++){ int U[30], n0=0; for(int p=0;p<25;p++) if(reps[r]>>p&1) U[n0++]=p;
    for(long k=0;k<npairs;k++){ int n=n0; unsigned Y=T[PY[k]], Z=T[PZ[k]];
      for(int p=0;p<25;p++){ if(Y>>p&1) U[n++]=25+p; }
      for(int p=0;p<25;p++){ if(Z>>p&1) U[n++]=50+p; }
      tests++; if(reducible_pts(U,n)){ hits++; if(hits<=3){ printf("REDUCIBLE 30-set:"); for(int i=0;i<n;i++) printf(" %d",U[i]); printf("\n"); } } }
    if(r%10==9) { printf("  orbit %d/%d done, tests so far %ld, hits %ld\n",r+1,nr,tests,hits); fflush(stdout); } }
  printf("total 30-set tests: %ld, reducible: %ld\n",tests,hits);
  return 0;
}
