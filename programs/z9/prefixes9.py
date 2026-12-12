# Removal-order prefixes p0,p1,...,p_{L-1} for (Z/9)^2 up to affine symmetry.
# p0 = 0 (translation); p1, p2, ... = one representative per orbit of the linear stabiliser of the
# earlier points (GL(2,Z/9), det coprime to 3). Valid: each p_i is not the midpoint of two distinct
# later prefix points. idx = 9x + y.
import sys
m=9; L=int(sys.argv[1])
G=[(a,b,c,d) for a in range(m) for b in range(m) for c in range(m) for d in range(m) if (a*d-b*c)%3]
def app(A,p): a,b,c,d=A; x,y=p; return ((a*x+b*y)%m,(c*x+d*y)%m)
def mid(p,q): return (((p[0]+q[0])*5)%m,((p[1]+q[1])*5)%m)
def valid(P):
    for i,p in enumerate(P):
        later=P[i+1:]
        for j in range(len(later)):
            for k in range(j+1,len(later)):
                if mid(later[j],later[k])==p: return False
    return True
pts=[(x,y) for x in range(m) for y in range(m)]
out=[]
def rec(P,stab):
    if len(P)==L:
        if valid(P): out.append(P)
        return
    seen=set()
    for w in pts:
        if w in P or w in seen: continue
        orb={app(A,w) for A in stab}; seen|=orb
        newstab=[A for A in stab if app(A,w)==w]
        rec(P+[w],newstab)
rec([(0,0)],G)
for P in out: print(" ".join(str(9*x+y) for x,y in P))
print("cases:",len(out),file=sys.stderr)
