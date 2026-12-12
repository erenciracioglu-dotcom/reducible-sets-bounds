# Independent occupancy-coverage enumeration for excluding 82-point sets in Z_15^2 (my own code).
# Weights w(s) in [0,10] on the 9 points s of F_3^2 with total 82 (deficit 8 from 90).
import itertools
P = [(x, y) for y in range(3) for x in range(3)]
idx = {p: i for i, p in enumerate(P)}
def add(p, q): return ((p[0]+q[0]) % 3, (p[1]+q[1]) % 3)
def neg(p): return ((-p[0]) % 3, (-p[1]) % 3)
def third(p, q): return neg(add(p, q))          # third point of the line through p, q
lines = set()
for p in P:
    for q in P:
        if p != q: lines.add(frozenset((p, q, third(p, q))))
lines = [tuple(sorted(l)) for l in lines]
assert len(lines) == 12
def collinear(a, b, c): return third(a, b) == c
def caseI(w): return any(all(w[idx[p]] == 10 for p in l) for l in lines)
def caseII(w):   # 10-centre with >= 3 opposite pairs of >= 9
    for c in P:
        if w[idx[c]] != 10: continue
        good = 0
        for l in lines:
            if c in l:
                o = [p for p in l if p != c]
                if all(w[idx[p]] >= 9 for p in o): good += 1
        if good >= 3: return True
    return False
def caseIII(w):  # triangle of 10s, side completions >= 9,8,8 (some order), plus another >= 9 elsewhere
    tens = [p for p in P if w[idx[p]] == 10]
    for a, b, c in itertools.combinations(tens, 3):
        if collinear(a, b, c): continue
        sides = [third(a, b), third(a, c), third(b, c)]
        sw = sorted((w[idx[s]] for s in sides), reverse=True)
        if not (sw[0] >= 9 and sw[1] >= 8 and sw[2] >= 8): continue
        rest = [p for p in P if p not in (a, b, c) and p not in sides]
        # need the >=9 side plus another >=9 among the rest
        if any(w[idx[p]] >= 9 for p in rest): return True
    return False
def caseIV(w):   # parallelogram A,B,E,D with E = B+D-A; lines DA, AB, BE each of weight >= 29
    for A, B, D in itertools.permutations(P, 3):
        if collinear(A, B, D): continue
        E = add(add(B, D), neg(A))
        ok = True
        for p, q in ((D, A), (A, B), (B, E)):
            if w[idx[p]] + w[idx[q]] + w[idx[third(p, q)]] < 29: ok = False; break
        if ok: return True
    return False
counts = {"I": 0, "II": 0, "III": 0, "IV": 0, "uncovered": 0}
unc = []
total = 0
for d in itertools.product(range(9), repeat=9):     # deficits
    if sum(d) != 8: continue
    total += 1
    w = [10 - x for x in d]
    if caseI(w): counts["I"] += 1
    elif caseII(w): counts["II"] += 1
    elif caseIII(w): counts["III"] += 1
    elif caseIV(w): counts["IV"] += 1
    else: counts["uncovered"] += 1; unc.append(w)
print("deficit vectors:", total, "(C(16,8) = 12870)")
print("first-match counts:", counts, " Astra: I 9207, II 963, III 2484, IV 216, uncovered 0")
for w in unc[:10]: print("uncovered example:", w)
# alternative classification order I, III, II, IV
c2 = {"I": 0, "III": 0, "II": 0, "IV": 0, "uncovered": 0}
for d in itertools.product(range(9), repeat=9):
    if sum(d) != 8: continue
    w = [10 - x for x in d]
    if caseI(w): c2["I"] += 1
    elif caseIII(w): c2["III"] += 1
    elif caseII(w): c2["II"] += 1
    elif caseIV(w): c2["IV"] += 1
    else: c2["uncovered"] += 1
print("order I, III, II, IV:", c2)
