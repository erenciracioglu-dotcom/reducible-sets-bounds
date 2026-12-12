exec(open('regen7.py').read().split("mine=[]")[0])
import os
kit='/home/claude/astra_lrat/proof7/'
files=sorted(f for f in os.listdir(kit) if f.endswith('.cnf'))
T={f:set(tuple(sorted(c)) for c in readcnf(kit+f)) for f in files}
def equivalent(P,ts):
    q,n,cls=encode(P); S=set(tuple(sorted(c)) for c in cls)
    D=lambda i,j: 49*q+i*q+j; A0=lambda v: 1+v
    units=set(c[0] for c in ts if len(c)==1)
    # 1) every clause of mine must be implied by theirs: either present, or its 3-literal version plus a unit killing the extra D literal
    for c in S-ts:
        ok=False
        if len(c)==2:
            for c3 in ts:
                if len(c3)==3 and set(c)<=set(c3):
                    extra=[l for l in c3 if l not in c][0]
                    if extra>0 and (-extra) in units: ok=True; break
        if not ok: return False,"mine has a clause theirs lacks"
    # 2) every clause of theirs not in mine must be TRUE under the intended meaning for every real solution:
    #    allowed forms: unit -D(n,j); or (-D(i,j), +A(v_i,0), +D(i+1,j)) (a correct counting step)
    cand=None
    for c in ts-S:
        if len(c)==1 and c[0]<0:
            d=-c[0]-49*q
            if d>0:
                i=(d-1)//q
                if i==n: continue
        if len(c)==3:
            neg=[l for l in c if l<0]; pos=sorted(l for l in c if l>0)
            if len(neg)==1 and len(pos)==2 and pos[0]<=49:   # +A(v,0) and +D(...)
                d1=-neg[0]-49*q; d2=pos[1]-49*q
                i1,j1=(d1-1)//q, d1-((d1-1)//q)*q; i2,j2=(d2-1)//q, d2-((d2-1)//q)*q
                if i2==i1+1 and j2==j1: continue
        return False,"unexplained clause %s"%(c,)
    return True,"ok"
covered=0
for P in cases:
    hits=[f for f in files if equivalent(P,T[f])[0]]
    print("prefix",[idx(p) for p in P],"->",hits if hits else "NOT COVERED")
    covered+= bool(hits)
print("my cases covered by an equivalent verified-UNSAT file: %d of %d"%(covered,len(cases)))
