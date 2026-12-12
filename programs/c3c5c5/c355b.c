/* Route 2 (written separately from c355.c): same question, different decomposition and different test.
   - the 10-sets of F_5^2 are found by testing ALL C(25,10) subsets (no heredity pruning)
   - GL(2,5) is used on layer 1 (Y) instead of layer 0; X runs over all candidates
   - reducibility is tested by repeated scans on a 75-bit mask (no midpoint counters)          */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned __int128 u128;
#define ONE ((u128)1)
static int R[75][75];                       /* R[p][u] = 2p - u in C3 x C5^2 */
static int pt(int a,int x,int y){ return 25*(((a%3)+3)%3) + 5*(((x%5)+5)%5) + (((y%5)+5)%5); }
static int reducible_mask(u128 S){
  int pts[75]; 
  for(;;){
    int n=0; for(int i=0;i<75;i++) if((S>>i)&1) pts[n++]=i;
    if(n==0) return 1;
    int removed=0;
    for(int i=0;i<n;i++){ int p=pts[i]; if(!((S>>p)&1)) continue;
      int mid=0; for(int j=0;j<n;j++){ int u=pts[j]; if(u==p || !((S>>u)&1)) continue; if((S>>R[p][u])&1){ mid=1; break; } }
      if(!mid){ S &= ~(ONE<<p); removed=1; } }
    if(!removed) return 0;
  }
}
static int popc(unsigned m){ return __builtin_popcount(m); }
int main(void){
  for(int p=0;p<75;p++) for(int u=0;u<75;u++){
    int pa=p/25,px=(p/5)%5,py=p%5, ua=u/25,ux=(u/5)%5,uy=u%5;
    R[p][u]=pt(2*pa-ua,2*px-ux,2*py-uy); }
  /* all reducible 10-subsets of F_5^2 by brute force over C(25,10) */
  unsigned *T=malloc(sizeof(unsigned)*200000); int nT=0; long tried=0;
  for(unsigned m=0;m<(1u<<25);m++){ if(popc(m)!=10) continue; tried++;
    u128 S=0; for(int i=0;i<25;i++) if(m>>i&1) S|=ONE<<i;    /* layer 0 copy */
    if(reducible_mask(S)) T[nT++]=m; }
  printf("10-subsets tried: %ld, reducible: %d\n",tried,nT);
  int NEG[25]; for(int i=0;i<25;i++) NEG[i]=pt(0,-(i/5),-(i%5));
  /* X: contains 0, no pair {u,-u} */
  unsigned *X=malloc(sizeof(unsigned)*nT); int nX=0;
  for(int i=0;i<nT;i++){ unsigned m=T[i]; if(!(m&1)) continue; int ok=1; for(int u=1;u<25;u++) if((m>>u&1)&&(m>>NEG[u]&1)) ok=0; if(ok) X[nX++]=m; }
  printf("X candidates: %d\n",nX);
  /* GL(2,5) orbit representatives of Y (canonical = minimum image) */
  int G[480][4],ng=0; for(int a=0;a<5;a++)for(int b=0;b<5;b++)for(int c=0;c<5;c++)for(int d=0;d<5;d++) if(((a*d-b*c)%5+5)%5){G[ng][0]=a;G[ng][1]=b;G[ng][2]=c;G[ng][3]=d;ng++;}
  int *Yr=malloc(sizeof(int)*nT); int nY=0;
  for(int i=0;i<nT;i++){ unsigned m=T[i], best=m;
    for(int g=0;g<ng;g++){ unsigned im=0; for(int p=0;p<25;p++) if(m>>p&1){ int x=p/5,y=p%5; im|=1u<<(5*((G[g][0]*x+G[g][1]*y)%5)+((G[g][2]*x+G[g][3]*y)%5)); } if(im<best) best=im; }
    if(best==m) Yr[nY++]=i; }
  printf("GL(2,5) orbits of Y: %d\n",nY);
  long tests=0,hits=0;
  for(int r=0;r<nY;r++){ unsigned Y=T[Yr[r]]; unsigned nY_=0; for(int p=0;p<25;p++) if(Y>>p&1) nY_|=1u<<NEG[p];
    u128 YM=0; for(int p=0;p<25;p++) if(Y>>p&1) YM|=ONE<<(25+p);
    for(int k=0;k<nT;k++){ unsigned Z=T[k]; if(Z&nY_) continue;
      u128 ZM=0; for(int p=0;p<25;p++) if(Z>>p&1) ZM|=ONE<<(50+p);
      for(int i=0;i<nX;i++){ u128 S=YM|ZM; for(int p=0;p<25;p++) if(X[i]>>p&1) S|=ONE<<p;
        tests++; if(reducible_mask(S)){ hits++; } } }
    if(r%20==19){ printf("  Y orbit %d/%d, tests %ld, hits %ld\n",r+1,nY,tests,hits); fflush(stdout);} }
  printf("route 2 total tests: %ld, reducible 30-sets: %ld\n",tests,hits);
  return 0;
}
