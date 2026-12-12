/* Minimal independent LRAT (RUP-only) proof checker, written from the format definition.
   usage: lratcheck file.cnf file.lrat
   For each added clause C with hints h1..hk: assign all literals of C false, then each hint clause
   must be unit (exactly one unassigned literal, the rest false) -> assign it true, or fully false ->
   conflict (step accepted). A satisfied hint, a hint with >=2 unassigned literals, a missing/deleted
   hint id, or running out of hints without conflict rejects the proof. Success = empty clause derived. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef struct { int *l; int n; } Cl;
static Cl *db=NULL; static long cap=0, maxid=0;
static signed char *val; static int *trail; static int nv;
static char *buf; static size_t blen, bpos;
static void die(const char*m,long id){ fprintf(stderr,"REJECT: %s (clause id %ld)\n",m,id); printf("RESULT: REJECTED\n"); exit(1); }
static int readfile(const char*fn){ FILE*f=fopen(fn,"rb"); if(!f) return 0; fseek(f,0,SEEK_END); blen=ftell(f); fseek(f,0,SEEK_SET);
  buf=malloc(blen+1); if(fread(buf,1,blen,f)!=blen) return 0; buf[blen]=0; fclose(f); bpos=0; return 1; }
static void skipws(void){ while(bpos<blen && (buf[bpos]==' '||buf[bpos]=='\t'||buf[bpos]=='\r'||buf[bpos]=='\n')) bpos++; }
static void skipline(void){ while(bpos<blen && buf[bpos]!='\n') bpos++; }
static int eof_(void){ skipws(); return bpos>=blen; }
static long rint_(void){ skipws(); int neg=0; if(buf[bpos]=='-'){neg=1;bpos++;} if(buf[bpos]<'0'||buf[bpos]>'9'){fprintf(stderr,"parse error at %zu\n",bpos); printf("RESULT: PARSE_ERROR\n"); exit(2);}
  long x=0; while(bpos<blen && buf[bpos]>='0'&&buf[bpos]<='9'){ x=x*10+(buf[bpos]-'0'); bpos++; } return neg?-x:x; }
static void put(long id,int*l,int n){ if(id>=cap){ long nc=cap?cap:1024; while(nc<=id) nc*=2; db=realloc(db,nc*sizeof(Cl)); memset(db+cap,0,(nc-cap)*sizeof(Cl)); cap=nc; }
  db[id].l=malloc((n?n:1)*sizeof(int)); memcpy(db[id].l,l,n*sizeof(int)); db[id].n=n; if(id>maxid) maxid=id; }
#define V(x) ((x)>0?(x):-(x))
static inline int lv(int l){ int s=val[V(l)]; return l>0?s:-s; }   /* +1 true, -1 false, 0 unassigned */
int main(int argc,char**argv){
  if(argc<3){fprintf(stderr,"usage\n");return 2;}
  if(!readfile(argv[1])){fprintf(stderr,"cannot read cnf\n");return 2;}
  int ncl=0; long nclDecl=0; int tmp[100000]; int tn=0; long id=0;
  while(!eof_()){ char c=buf[bpos]; if(c=='c'){skipline();continue;} if(c=='p'){ bpos++; skipws(); bpos+=3; nv=(int)rint_(); nclDecl=rint_(); continue; }
    long x=rint_(); if(x==0){ id++; put(id,tmp,tn); tn=0; ncl++; } else { if(V(x)>nv){fprintf(stderr,"var out of range\n");return 2;} tmp[tn++]=(int)x; } }
  if(ncl!=nclDecl){fprintf(stderr,"clause count mismatch %d vs %ld\n",ncl,nclDecl);}
  free(buf);
  val=calloc(nv+1,1); trail=malloc((nv+1)*sizeof(int));
  if(!readfile(argv[2])){fprintf(stderr,"cannot read lrat\n");return 2;}
  long lastid=ncl, steps=0, dels=0; int empty=0; static int lits[100000]; static long hints[2000000];
  while(!eof_()){
    if(buf[bpos]=='c'){skipline();continue;}
    long cid=rint_(); skipws();
    if(buf[bpos]=='d'){ bpos++; for(;;){ long d=rint_(); if(d==0) break; if(d<=0||d>maxid||!db[d].l) die("deleting unknown clause",d); free(db[d].l); db[d].l=NULL; } dels++; continue; }
    if(cid<=lastid) die("non-increasing clause id",cid);
    int n=0; for(;;){ long x=rint_(); if(x==0) break; if(V(x)>nv) die("variable out of range",cid); lits[n++]=(int)x; }
    long nh=0; for(;;){ long h=rint_(); if(h==0) break; if(h<0) die("RAT hint found (not supported, proof claimed RUP-only)",cid); hints[nh++]=h; }
    int tl=0, conflict=0;
    for(int i=0;i<n && !conflict;i++){ int l=lits[i]; int s=lv(l); if(s==-1) continue; if(s==1){ conflict=1; break; } val[V(l)]=(l>0)?-1:1; trail[tl++]=V(l); }
    for(long i=0;i<nh && !conflict;i++){ long h=hints[i]; if(h>maxid||!db[h].l) die("hint refers to missing clause",cid);
      Cl*c=&db[h]; int un=0, unl=0, sat=0;
      for(int j=0;j<c->n;j++){ int s=lv(c->l[j]); if(s==1){sat=1;break;} if(s==0){un++;unl=c->l[j];} }
      if(sat) die("hint clause already satisfied",cid);
      if(un==0){ conflict=1; break; }
      if(un>1) die("hint clause not unit",cid);
      val[V(unl)]=(unl>0)?1:-1; trail[tl++]=V(unl); }
    for(int i=0;i<tl;i++) val[trail[i]]=0;
    if(!conflict) die("hints did not lead to a conflict",cid);
    put(cid,lits,n); lastid=cid; steps++; if(n==0){ empty=1; break; }
  }
  printf("vars=%d cnf_clauses=%d added=%ld deletion_lines=%ld empty_clause=%s\n",nv,ncl,steps,dels,empty?"yes":"no");
  printf("RESULT: %s\n", empty? "VERIFIED (formula is unsatisfiable)" : "NOT_VERIFIED (no empty clause)");
  return empty?0:1;
}
