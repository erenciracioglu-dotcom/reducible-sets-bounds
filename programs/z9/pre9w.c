/* Claude's independent search on (Z/9)^2 (MSVC port of pre9b.c):
   removal-prefix constraints + block caps. For a reducible S with removal order p0..p_{L-1}, tail T:
   (a) tail points x = 2p_i - p_j (i<j) are excluded, (b) tail points x,y with x+y = 2p_i conflict,
   (c) T is reducible, (d) S meets every block (coset of 3(Z/9)^2) in a cap.
   Open-block masks are filtered by conflicts (bit operations); the peeling test is applied to the
   chosen partial tail when it has >= 12 points and always at a leaf.
   Bound = |P|+|U| + min(sum of best conflict-free mask sizes, avail - max_i matched pairs around p_i).
   usage: pre9w target stop_first p0 p1 ...   (idx = 9x + y)                                        */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <intrin.h>
typedef unsigned long long u64;
typedef struct { u64 lo, hi; } M128;
static M128 mzero(void){ M128 r; r.lo=0; r.hi=0; return r; }
static M128 mbit(int i){ M128 r=mzero(); if(i<64) r.lo=1ULL<<i; else r.hi=1ULL<<(i-64); return r; }
static M128 mor(M128 a, M128 b){ M128 r; r.lo=a.lo|b.lo; r.hi=a.hi|b.hi; return r; }
static M128 mand(M128 a, M128 b){ M128 r; r.lo=a.lo&b.lo; r.hi=a.hi&b.hi; return r; }
static int mnz(M128 a){ return (a.lo|a.hi)!=0; }
static int mhas(M128 a,int i){ return i<64 ? (int)((a.lo>>i)&1) : (int)((a.hi>>(i-64))&1); }
static int mpc(M128 a){ return (int)(__popcnt64(a.lo)+__popcnt64(a.hi)); }
static int MID[81][81], REF[81][81], GPT[9][9], BLK[81], LOC[81];
static int P[16], L, target, stopfirst; static int excl[81]; static M128 CONF[81];
static int cmask[9][512], csize[9][512], ncm[9]; static M128 cpts[9][512], cconf[9][512];
static int U[96], nu=0; static M128 UM; static long long nodes=0, found=0, peels=0;
static int pc9(int m){ int c=0; while(m){c+=m&1;m>>=1;} return c; }
static int reducibleU(void){
  static int cnt[81], in[81], q[96]; int qh=0,qt=0,i,j,rem=0; peels++;
  for(i=0;i<nu;i++){ in[U[i]]=1; cnt[U[i]]=0; }
  for(i=0;i<nu;i++) for(j=i+1;j<nu;j++){ int mm=MID[U[i]][U[j]]; if(in[mm]) cnt[mm]++; }
  for(i=0;i<nu;i++) if(cnt[U[i]]==0) q[qt++]=U[i];
  while(qh<qt){ int y=q[qh++]; in[y]=0; rem++;
    for(i=0;i<nu;i++){ int z=U[i]; if(!in[z]) continue; { int mm=MID[y][z]; if(in[mm]){ if(--cnt[mm]==0) q[qt++]=mm; } } } }
  for(i=0;i<nu;i++) in[U[i]]=0; return rem==nu;
}
static void dfs(int open){
  int size, sumbest=0, best=-1, bestlen=1<<30, first[9], b, c, i, x, bnd, na, rest;
  M128 avail=mzero();
  nodes++;
  size=L+nu;
  if(!open){ if(size>=target && reducibleU()){ found++; printf("FOUND (%d): prefix",size); for(i=0;i<L;i++) printf(" %d",P[i]); printf(" | tail"); for(i=0;i<nu;i++) printf(" %d",U[i]); printf("\n"); fflush(stdout); if(stopfirst) exit(0);} return; }
  for(b=0;b<9;b++){ int k=0, f=-1; if(!(open>>b&1)) continue;
    for(c=0;c<ncm[b];c++){ if(mnz(mand(cconf[b][c],UM))) continue; if(f<0) f=c; k++; avail=mor(avail,cpts[b][c]); }
    if(k==0) return;
    first[b]=f; sumbest+=csize[b][f];
    if(k<bestlen){bestlen=k;best=b;} }
  bnd=sumbest; na=mpc(avail);
  for(i=0;i<L;i++){ int pairs=0; for(x=0;x<81;x++) if(mhas(avail,x)){ int y=REF[P[i]][x]; if(y>x && mhas(avail,y)) pairs++; }
    if(na-pairs<bnd) bnd=na-pairs; }
  if(size+bnd<target) return;
  b=best; rest=open&~(1<<b);
  for(c=0;c<ncm[b];c++){ int save, mk, l; M128 saveM;
    if(mnz(mand(cconf[b][c],UM))) continue;
    if(size+csize[b][c]+(sumbest-csize[b][first[b]])<target) break;
    save=nu; saveM=UM; mk=cmask[b][c];
    for(l=0;l<9;l++) if(mk>>l&1){ U[nu++]=GPT[b][l]; UM=mor(UM,mbit(GPT[b][l])); }
    if(nu<12 || mk==0 || reducibleU()) dfs(rest);
    nu=save; UM=saveM; }
}
int main(int argc,char**argv){
  int a,b,i,j,k,x,y,nl=0,lines[12]; time_t t0;
  if(argc<4){ fprintf(stderr,"usage: pre9w target stop_first p0 p1 ...\n"); return 2; }
  target=atoi(argv[1]); stopfirst=atoi(argv[2]); L=argc-3; for(i=0;i<L;i++) P[i]=atoi(argv[3+i]);
  UM=mzero();
  for(a=0;a<81;a++)for(b=0;b<81;b++){int ax=a/9,ay=a%9,bx=b/9,by=b%9;
    MID[a][b]=(((ax+bx)*5)%9)*9+((ay+by)*5)%9; REF[a][b]=(((2*ax-bx)%9+9)%9)*9+(((2*ay-by)%9+9)%9);}
  for(x=0;x<9;x++)for(y=0;y<9;y++){ int blk=(x%3)*3+(y%3), loc=(x/3)*3+(y/3); GPT[blk][loc]=x*9+y; BLK[x*9+y]=blk; LOC[x*9+y]=loc; }
  for(i=0;i<L;i++) for(j=i+1;j<L;j++) for(k=j+1;k<L;k++) if(MID[P[j]][P[k]]==P[i]){ printf("INVALID prefix\n"); return 0; }
  memset(excl,0,sizeof excl);
  for(i=0;i<L;i++){ excl[P[i]]=1; for(j=i+1;j<L;j++) excl[REF[P[i]][P[j]]]=1; }
  for(x=0;x<81;x++){ CONF[x]=mzero(); if(excl[x]) continue; for(i=0;i<L;i++){ int yy=REF[P[i]][x]; if(yy!=x && !excl[yy]) CONF[x]=mor(CONF[x],mbit(yy)); } }
  { int p,dx,dy; for(p=0;p<9;p++)for(dx=0;dx<3;dx++)for(dy=0;dy<3;dy++){ int px=p/3,py=p%3,Lm,dup=0; if(!dx&&!dy)continue;
    Lm=(1<<p)|(1<<(((px+dx)%3)*3+(py+dy)%3))|(1<<(((px+2*dx)%3)*3+(py+2*dy)%3));
    for(i=0;i<nl;i++) if(lines[i]==Lm) dup=1; if(!dup) lines[nl++]=Lm; } }
  if(nl!=12){ fprintf(stderr,"setup error\n"); return 1; }
  for(b=0;b<9;b++){ int pm=0, forb=0, s, mk, l; for(i=0;i<L;i++) if(BLK[P[i]]==b) pm|=1<<LOC[P[i]];
    for(l=0;l<9;l++) if(excl[GPT[b][l]]) forb|=1<<l;
    ncm[b]=0;
    for(s=4;s>=0;s--) for(mk=0;mk<512;mk++){ int S, ok=1; M128 pts=mzero(), cf=mzero();
      if(pc9(mk)!=s || (mk&forb) || (mk&pm)) continue;
      S=mk|pm; for(i=0;i<nl;i++) if((S&lines[i])==lines[i]) ok=0; if(!ok) continue;
      for(l=0;l<9;l++) if(mk>>l&1){ pts=mor(pts,mbit(GPT[b][l])); cf=mor(cf,CONF[GPT[b][l]]); }
      if(mnz(mand(cf,pts))) continue;
      cmask[b][ncm[b]]=mk; csize[b][ncm[b]]=s; cpts[b][ncm[b]]=pts; cconf[b][ncm[b]]=cf; ncm[b]++; } }
  t0=time(NULL);
  dfs(0x1FF);
  printf("prefix"); for(i=0;i<L;i++) printf(" %d",P[i]); printf(" target=%d: nodes=%lld found=%lld peels=%lld secs=%ld\n",target,nodes,found,peels,(long)(time(NULL)-t0));
  fflush(stdout);
  return 0;
}
