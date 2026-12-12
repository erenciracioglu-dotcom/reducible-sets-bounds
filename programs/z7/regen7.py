# Independent regeneration of the 7x7 case split and CNF encoding described in Astra's README,
# written from the mathematical definition (no code from the kit is used or imported).
import itertools, sys, os
m=7; N=m*m
def idx(p): return p[0]+m*p[1]            # kit convention: x + m*y
def pt(i): return (i%m, i//m)
inv2=4
def mid(a,b): return (((a[0]+b[0])*inv2)%m, ((a[1]+b[1])*inv2)%m)
P0,P1,Q=(0,0),(1,0),(0,1)
axis=[(a,0) for a in range(2,m)]
def prefix_ok(P):
    for i,p in enumerate(P):
        later=P[i+1:]
        for y,z in itertools.combinations(later,2):
            if mid(y,z)==p: return False
    return True
cases=[]
for k in range(0,len(axis)+1):
    for L in itertools.permutations(axis,k):
        P=[P0,P1]+list(L)+[Q]
        if prefix_ok(P): cases.append(P)
print("valid prefixes:",len(cases))
def encode(P,target=20):
    q=target-len(P); Pset=set(P)
    excl=set()
    for i,p in enumerate(P):
        for y in P[i+1:]:
            for xi in range(N):
                x=pt(xi)
                if x in Pset or x==y: continue
                if mid(x,y)==p: excl.add(x)
    cand=sorted([pt(i) for i in range(N) if pt(i) not in Pset and pt(i) not in excl], key=idx)
    n=len(cand); cset=set(cand)
    A=lambda v,t: 1+v+N*t
    D=lambda i,j: N*q+i*q+j
    cls=[]
    cls.append((D(0,q),))
    for i in range(n):
        for j in range(1,q+1):
            if j>n-i: cls.append((-D(i,j),)); continue
            vi=idx(cand[i])
            if i+1<n or j<=n-(i+1):
                # absent vertex i -> need j among the rest
                if j<=n-(i+1): cls.append((-D(i,j), A(vi,0), D(i+1,j)))
                else: cls.append((-D(i,j), A(vi,0)))
            else:
                cls.append((-D(i,j), A(vi,0)))
            if j>1: cls.append((-D(i,j), D(i+1,j-1)))
    # conflicts: two tail points whose midpoint is a prefix point
    for a,b in itertools.combinations(cand,2):
        if mid(a,b) in Pset: cls.append((-A(idx(a),0), -A(idx(b),0)))
    # peeling rounds
    for x in cand:
        for y,z in itertools.combinations(cand,2):
            if x in (y,z) or mid(y,z)!=x: continue
            for t in range(q):
                c=[-A(idx(x),t),-A(idx(y),t),-A(idx(z),t)]
                if t<q-1: c.append(A(idx(x),t+1))
                cls.append(tuple(c))
    return q,n,cls
def readcnf(fn):
    out=[]; cur=[]
    for line in open(fn):
        if line.startswith(('c','p')): continue
        for tok in line.split():
            v=int(tok)
            if v==0: out.append(tuple(cur)); cur=[]
            else: cur.append(v)
    return out
mine=[]
for P in cases:
    q,n,cls=encode(P); mine.append((P,q,n,set(tuple(sorted(c)) for c in cls)))
kit='/home/claude/astra_lrat/proof7'
for f in sorted(os.listdir(kit)):
    if not f.endswith('.cnf'): continue
    theirs=[tuple(sorted(c)) for c in readcnf(os.path.join(kit,f))]
    ts=set(theirs)
    best=None
    for P,q,n,S in mine:
        extra=len(ts-S); missing=len(S-ts)
        if best is None or (extra,missing)<best[0]: best=((extra,missing),P,q,n,len(S))
    (extra,missing),P,q,n,ns=best
    print(f"{f}: their clauses={len(theirs)} (distinct {len(ts)}) | best match prefix={[idx(p) for p in P]} q={q} n={n} mine={ns} | clauses of theirs NOT in my encoding={extra} | mine not in theirs={missing}")
