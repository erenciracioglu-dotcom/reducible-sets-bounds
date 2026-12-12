import sys
sys.argv=['x']
exec(open('regen7.py').read().split("mine=[]")[0])   # reuse my definitions only (cases, encode, readcnf)
def their_candidates(fn,q):
    cl=readcnf(fn); N_=49
    pos={}
    for c in cl:
        if len(c)==3 and c[0]<0 and -c[0]>N_*q and 1<=c[1]<=N_ and c[2]>N_*q:
            d=-c[0]-N_*q; i=(d-1)//q; j=d-i*q
            if j==1: pos[i]=c[1]-1
    return [pos[i] for i in sorted(pos)], cl
for f,P in [('case01.cnf',cases[0]),('case06.cnf',None)]:
    pass
kit='/home/claude/astra_lrat/proof7/'
P=[(0,0),(1,0),(0,1)]
q,n,cls=encode(P)
tc,tcl=their_candidates(kit+'case01.cnf',17)
mine_c=sorted([idx(x) for x in [pt(i) for i in range(49)] if True])
q2,n2,_=encode(P)
# my candidates
Pset=set(P)
excl=set()
for i,p in enumerate(P):
    for y in P[i+1:]:
        for xi in range(49):
            x=pt(xi)
            if x in Pset or x==y: continue
            if mid(x,y)==p: excl.add(xi if False else idx(x))
my=[i for i in range(49) if pt(i) not in Pset and i not in excl]
print("their candidate list (len %d):"%len(tc), tc)
print("my candidate list   (len %d):"%len(my), my)
print("in theirs not mine:", sorted(set(tc)-set(my)), " in mine not theirs:", sorted(set(my)-set(tc)))
print("my exclusions:", sorted(excl))
# their unit clauses on A(v,0)
units=[c for c in tcl if len(c)==1]
print("their unit clauses:", [u for u in units if abs(u[0])<=49*17][:20], "... total units", len(units))
