/* pre9 with cheap per-node work: open-block masks are filtered by conflicts only (bit operations);
   the reducibility (peeling) test is applied to the chosen partial tail when it has >= 12 points,
   and always to the complete tail at a leaf. Bound = |P|+|U| + min(sum of best conflict-free mask
   sizes, avail - max_i matched pairs around p_i).  usage: pre9b target stop_first p0 p1 ...      */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
typedef unsigned __int128 u128;
#define BIT(i) (((u128)1)<<(i))
#define HAS(x,i) ((int)(((x)>>(i))&1))
static int MID[81][81], REF[81][81], GPT[9][9], BLK[81], LOC[81];
static int P[16], L, target, stopfirst; static int excl[81]; static u128 CONF[81];
static int cmask[9][512], csize[9][512], ncm[9]; static u128 cpts[9][512], cconf[9][512];
static int U[96], nu=0; static u128 UM=0; static long long nodes=0, found=0, peels=0;
static u128 PAIRMASK[16][81];
static int pc(int m){ int c=0; while(m){c+=m&1;m>>=1;} return c; }
static int pc128(u128 x){ return __builtin_popcountll((unsigned long long)x)+__builtin_popcountll((unsigned long long)(x>>64)); }
static int reducibleU(void){
  static int cnt[81], in[81], q[96]; int qh=0,qt=0,i,j; peels++;
  for(i=0;i<nu;i++){ in[U[i]]=1; cnt[U[i]]=0; }
  for(i=0;i<nu;i++) for(j=i+1;j<nu;j++){ int mm=MID[U[i]][U[j]]; if(in[mm]) cnt[mm]++; }
  for(i=0;i<nu;i++) if(cnt[U[i]]==0) q[qt++]=U[i];
  int rem=0; while(qh<qt){ int y=q[qh++]; in[y]=0; rem++;
    for(i=0;i<nu;i++){ int z=U[i]; if(!in[z]) continue; int mm=MID[y][z]; if(in[mm]){ if(--cnt[mm]==0) q[qt++]=mm; } } }
  for(i=0;i<nu;i++) in[U[i]]=0; return rem==nu;
}
static void dfs(int open){
  nodes++;
  int size=L+nu;
  if(!open){ if(size>=target && reducibleU()){ found++; printf("FOUND (%d): prefix",size); for(int i=0;i<L;i++) printf(" %d",P[i]); printf(" | tail"); for(int i=0;i<nu;i++) printf(" %d",U[i]); printf("\n"); fflush(stdout); if(stopfirst) exit(0);} return; }
  int sumbest=0, best=-1, bestlen=1<<30; u128 avail=0; int first[9], cntb[9];
  for(int b=0;b<9;b++){ if(!(open>>b&1)) continue; int k=0, f=-1;
    for(int c=0;c<ncm[b];c++){ if(cconf[b][c]&UM) continue; if(f<0) f=c; k++; avail|=cpts[b][c]; }
    if(k==0) return;   /* empty mask is always conflict-free, so this does not happen */
    first[b]=f; cntb[b]=k; sumbest+=csize[b][f];
    if(k<bestlen){bestlen=k;best=b;} }
  int bnd=sumbest, na=pc128(avail);
  for(int i=0;i<L;i++){ int pairs=pc128(avail&PAIRMASK[i][0]) ; (void)pairs; }
  for(int i=0;i<L;i++){ int pairs=0; for(int x=0;x<81;x++) if(HAS(avail,x)){ int y=REF[P[i]][x]; if(y>x && HAS(avail,y)) pairs++; }
    if(na-pairs<bnd) bnd=na-pairs; }
  if(size+bnd<target) return;
  int b=best, rest=open&~(1<<b);
  for(int c=0;c<ncm[b];c++){ if(cconf[b][c]&UM) continue;
    if(size+csize[b][c]+(sumbest-csize[b][first[b]])<target) break;
    int save=nu; u128 saveM=UM; int mk=cmask[b][c];
    for(int l=0;l<9;l++) if(mk>>l&1){ U[nu++]=GPT[b][l]; UM|=BIT(GPT[b][l]); }
    if(nu<12 || mk==0 || reducibleU()) dfs(rest);
    nu=save; UM=saveM; }
}
int main(int argc,char**argv){
  target=atoi(argv[1]); stopfirst=atoi(argv[2]); L=argc-3; for(int i=0;i<L;i++) P[i]=atoi(argv[3+i]);
  for(int a=0;a<81;a++)for(int b=0;b<81;b++){int ax=a/9,ay=a%9,bx=b/9,by=b%9;
    MID[a][b]=(((ax+bx)*5)%9)*9+((ay+by)*5)%9; REF[a][b]=(((2*ax-bx)%9+9)%9)*9+(((2*ay-by)%9+9)%9);}
  for(int x=0;x<9;x++)for(int y=0;y<9;y++){ int blk=(x%3)*3+(y%3), loc=(x/3)*3+(y/3); GPT[blk][loc]=x*9+y; BLK[x*9+y]=blk; LOC[x*9+y]=loc; }
  for(int i=0;i<L;i++) for(int j=i+1;j<L;j++) for(int k=j+1;k<L;k++) if(MID[P[j]][P[k]]==P[i]){ printf("INVALID prefix\n"); return 0; }
  memset(excl,0,sizeof excl);
  for(int i=0;i<L;i++){ excl[P[i]]=1; for(int j=i+1;j<L;j++) excl[REF[P[i]][P[j]]]=1; }
  for(int x=0;x<81;x++){ CONF[x]=0; if(excl[x]) continue; for(int i=0;i<L;i++){ int y=REF[P[i]][x]; if(y!=x && !excl[y]) CONF[x]|=BIT(y); } }
  int lines[12],nl=0;
  for(int p=0;p<9;p++)for(int dx=0;dx<3;dx++)for(int dy=0;dy<3;dy++){ if(!dx&&!dy)continue;
    int px=p/3,py=p%3; int Lm=(1<<p)|(1<<(((px+dx)%3)*3+(py+dy)%3))|(1<<(((px+2*dx)%3)*3+(py+2*dy)%3));
    int dup=0; for(int i=0;i<nl;i++) if(lines[i]==Lm) dup=1; if(!dup) lines[nl++]=Lm; }
  for(int b=0;b<9;b++){ int pm=0, forb=0; for(int i=0;i<L;i++) if(BLK[P[i]]==b) pm|=1<<LOC[P[i]];
    for(int l=0;l<9;l++) if(excl[GPT[b][l]]) forb|=1<<l;
    ncm[b]=0;
    for(int s=4;s>=0;s--) for(int mk=0;mk<512;mk++){ if(pc(mk)!=s || (mk&forb) || (mk&pm)) continue;
      int S=mk|pm, ok=1; for(int i=0;i<nl;i++) if((S&lines[i])==lines[i]) ok=0; if(!ok) continue;
      u128 pts=0, cf=0; for(int l=0;l<9;l++) if(mk>>l&1){ pts|=BIT(GPT[b][l]); cf|=CONF[GPT[b][l]]; }
      if(cf&pts) continue;      /* internal conflict */
      cmask[b][ncm[b]]=mk; csize[b][ncm[b]]=s; cpts[b][ncm[b]]=pts; cconf[b][ncm[b]]=cf; ncm[b]++; } }
  time_t t0=time(NULL);
  dfs(0x1FF);
  printf("prefix"); for(int i=0;i<L;i++) printf(" %d",P[i]); printf(" target=%d: nodes=%lld found=%lld peels=%lld secs=%ld\n",target,nodes,found,peels,(long)(time(NULL)-t0));
  return 0;
}
