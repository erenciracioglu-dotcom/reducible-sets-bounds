/* Exact search for M(m,2): the largest "non-midpoint reducible" subset of (Z/m)^2, m odd <= 11.
   Reducible: points can be removed one by one, each not the midpoint of two distinct remaining points.
   Reverse view (growth): start from a point, repeatedly add a point that is NOT the midpoint of two
   current points. Each set is generated once via a canonical removal order (always remove the
   smallest-index removable non-base point). Prune with |C| + |A| - (matching of incompatible pairs),
   where A = points not in C and not midpoints of C; u,v in A are incompatible if 2u-v and 2v-u are in C.
   usage: mred m target mode   mode 0 = no symmetry (counts every labelled set once)
                               mode 1 = affine base (0,0),(1,0),third point (m prime only)            */
#include <stdio.h>
#include <stdlib.h>
typedef unsigned __int128 u128;
static int m,n,target,MID[128][128],REF[128][128];
static long long nodes=0,hits=0; static int best=0,bestseq[128],seq[128];
static u128 FULL;
#define BIT(i) (((u128)1)<<(i))
#define HAS(x,i) ((int)(((x)>>(i))&1))
static inline int pc(u128 x){return __builtin_popcountll((unsigned long long)x)+__builtin_popcountll((unsigned long long)(x>>64));}
static void dfs(u128 C,u128 midC,u128 R,int size){
  nodes++;
  if(size>best){best=size;for(int i=0;i<size;i++)bestseq[i]=seq[i];}
  if(size>=target){hits++;return;}
  u128 A=FULL&~(C|midC); int a=pc(A); if(size+a<target)return;
  int L[128],k=0; for(int i=0;i<n;i++) if(HAS(A,i)) L[k++]=i;
  char mt[128]={0}; int nm=0;
  for(int i=0;i<k;i++) if(!mt[i]) for(int j=i+1;j<k;j++) if(!mt[j]){
      int u=L[i],v=L[j]; if(HAS(C,REF[u][v])&&HAS(C,REF[v][u])){mt[i]=mt[j]=1;nm++;break;} }
  if(size+a-nm<target)return;
  for(int t=0;t<k;t++){ int x=L[t], ok=1;
    for(int y=0;y<x&&ok;y++) if(HAS(R,y)&&!HAS(midC,y)&&!HAS(C,REF[y][x])) ok=0;  /* canonical order */
    if(!ok)continue;
    u128 nmid=midC; for(int c=0;c<n;c++) if(HAS(C,c)) nmid|=BIT(MID[x][c]);
    seq[size]=x; dfs(C|BIT(x),nmid,R|BIT(x),size+1); }
}
int main(int argc,char**argv){
  m=atoi(argv[1]);target=atoi(argv[2]);int mode=atoi(argv[3]);n=m*m;FULL=0;for(int i=0;i<n;i++)FULL|=BIT(i);
  int inv2=(m+1)/2;
  for(int a=0;a<n;a++)for(int b=0;b<n;b++){int ax=a/m,ay=a%m,bx=b/m,by=b%m;
    MID[a][b]=(((ax+bx)*inv2)%m)*m+((ay+by)*inv2)%m;
    REF[a][b]=(((2*ax-bx)%m+m)%m)*m+(((2*ay-by)%m+m)%m);}
  if(mode==0){ dfs(0,0,0,0); }
  else{ int P0=0,P1=1*m+0; int thirds[16],nt=0; thirds[nt++]=0*m+1;           /* (0,1) */
    for(int a=2;a<m;a++) if(a!=inv2) thirds[nt++]=a*m+0;                      /* (a,0), a != midpoint */
    for(int t=0;t<nt;t++){ int P2=thirds[t]; u128 C=BIT(P0)|BIT(P1)|BIT(P2);
      u128 mid=BIT(MID[P0][P1])|BIT(MID[P0][P2])|BIT(MID[P1][P2]);
      seq[0]=P0;seq[1]=P1;seq[2]=P2; long long h0=hits,n0=nodes;
      dfs(C,mid,0,3);
      fprintf(stderr,"  base third=(%d,%d): nodes %lld, sets reaching target %lld\n",P2/m,P2%m,nodes-n0,hits-h0);} }
  printf("m=%d target=%d mode=%d: nodes=%lld  sets_reaching_target=%lld  best_seen=%d\n",m,target,mode,nodes,hits,best);
  printf("example (growth order):");for(int i=0;i<best;i++)printf(" (%d,%d)",bestseq[i]/m,bestseq[i]%m);printf("\n");
  return 0;}
