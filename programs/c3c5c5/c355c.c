/* Positive control: same pipeline as c355.c, but layer 2 gets 9 points (a 10-set minus one point).
   Stops at the first reducible 29-set and prints it.                                              */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int MID[75][75];
static int reducible_pts(const int*U,int n){
  static int cnt[75], in[75], q[80]; int qh=0,qt=0,rem=0;
  for(int i=0;i<n;i++){ in[U[i]]=1; cnt[U[i]]=0; }
  for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){ int m=MID[U[i]][U[j]]; if(in[m]) cnt[m]++; }
  for(int i=0;i<n;i++) if(cnt[U[i]]==0) q[qt++]=U[i];
  while(qh<qt){ int y=q[qh++]; in[y]=0; rem++; for(int i=0;i<n;i++){ int z=U[i]; if(!in[z]) continue; int m=MID[y][z]; if(in[m]){ if(--cnt[m]==0) q[qt++]=m; } } }
  for(int i=0;i<n;i++) in[U[i]]=0; return rem==n;
}
static unsigned T[100000]; static int nT=0;
static int red25(unsigned m){ int U[25],n=0; for(int i=0;i<25;i++) if(m>>i&1) U[n++]=i; return reducible_pts(U,n); }
static void gen(int s,int k,unsigned m){ if(k==10){ if(red25(m)) T[nT++]=m; return; }
  for(int i=s;i<=25-(10-k);i++){ unsigned m2=m|(1u<<i); if(k>=2&&!red25(m2)) continue; gen(i+1,k+1,m2);} }
int main(void){
  for(int a=0;a<75;a++) for(int b=0;b<75;b++){ int la=a/25,xa=(a/5)%5,ya=a%5,lb=b/25,xb=(b/5)%5,yb=b%5;
    MID[a][b]=25*(((la+lb)*2)%3)+5*(((xa+xb)*3)%5)+((ya+yb)*3)%5; }
  gen(0,0,0); int NEG[25]; for(int a=0;a<25;a++) NEG[a]=5*((5-a/5)%5)+((5-a%5)%5);
  long tests=0;
  for(int i=0;i<nT;i++){ unsigned X=T[i]; if(!(X&1)) continue; int ok=1; for(int u=1;u<25;u++) if((X>>u&1)&&(X>>NEG[u]&1)) ok=0; if(!ok) continue;
    for(int j=0;j<nT;j++){ unsigned Y=T[j], nYm=0; for(int p=0;p<25;p++) if(Y>>p&1) nYm|=1u<<NEG[p];
      for(int k=0;k<nT;k++){ unsigned Z=T[k]; if(Z&nYm) continue;
        for(int d=0;d<25;d++){ if(!(Z>>d&1)) continue; unsigned Z9=Z&~(1u<<d);
          int U[30],n=0; for(int p=0;p<25;p++){ if(X>>p&1) U[n++]=p; } for(int p=0;p<25;p++){ if(Y>>p&1) U[n++]=25+p; } for(int p=0;p<25;p++){ if(Z9>>p&1) U[n++]=50+p; }
          tests++; if(reducible_pts(U,n)){ printf("found reducible %d-set after %ld tests:",n,tests); for(int t=0;t<n;t++) printf(" %d",U[t]); printf("\n"); return 0; } } } } }
  printf("no 29-set found (%ld tests)\n",tests); return 0;
}
