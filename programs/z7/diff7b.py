exec(open('regen7.py').read().split("mine=[]")[0])
kit='/home/claude/astra_lrat/proof7/'
P=[(0,0),(1,0),(0,1)]; q,n,cls=encode(P)
S=set(tuple(sorted(c)) for c in cls)
T=[tuple(sorted(c)) for c in readcnf(kit+'case01.cnf')]
def name(l):
    v=abs(l); s='-' if l<0 else '+'
    if v<=49*q: t=(v-1)//49; return f"{s}A({(v-1)%49},{t})"
    d=v-49*q; i=(d-1)//q; j=d-i*q; return f"{s}D({i},{j})"
extra=[c for c in T if c not in S]; missing=[c for c in S if c not in set(T)]
print("n =",n,"q =",q)
print("theirs-not-mine:"); [print("  ",[name(l) for l in c]) for c in extra]
print("mine-not-theirs:"); [print("  ",[name(l) for l in c]) for c in missing]
