# Fresh check of Astra's 77-point witness in Z_15^2 (index x + 15y, growth order).
W = """81 80 79 64 96 65 66 95 63 94
78 50 62 110 51 49 36 111 126 157
52 35 142 48 34 141 20 125 109 93
173 47 204 77 61 76 158 188 60 33
19 92 172 67 187 220 108 82 75 203
91 202 98 219 90 107 46 114 218 106
10 9 113 129 122 121 24 144 8 39
130 137 25 145 138 32 18"""
idx = [int(t) for t in W.split()]
pts = [(i % 15, i // 15) for i in idx]
assert len(idx) == 77 and len(set(idx)) == 77 and all(0 <= i < 225 for i in idx)
# growth condition: each new point is not the midpoint of two distinct earlier points  (2p = u + w mod 15)
cur = []
for k, p in enumerate(pts):
    S = set(cur)
    bad = any(((2*p[0] - u[0]) % 15, (2*p[1] - u[1]) % 15) in S and ((2*p[0]-u[0]) % 15, (2*p[1]-u[1]) % 15) != u for u in cur)
    if bad:
        print("growth condition FAILS at step", k, p); raise SystemExit(1)
    cur.append(p)
print("growth order valid for all 77 points")
# independent peel check (remove any point that is not a midpoint of two remaining)
rest = set(pts)
while rest:
    rem = [p for p in rest if not any(((2*p[0]-u[0]) % 15, (2*p[1]-u[1]) % 15) in rest and ((2*p[0]-u[0]) % 15, (2*p[1]-u[1]) % 15) != u for u in rest if u != p)]
    if not rem: print("peel STUCK at", len(rest)); raise SystemExit(1)
    for p in rem[:1]: rest.discard(p)
print("peel check: reducible")
# occupancy of the nine cosets of 3*Z15^2 (indexed by (x mod 3, y mod 3)) and of the 25 cosets of 5*Z15^2
from collections import Counter
c3 = Counter((x % 3, y % 3) for x, y in pts); c5 = Counter((x % 5, y % 5) for x, y in pts)
print("rows (coset of F5^2-part) sizes by (x mod 3, y mod 3):", sorted(c3.items()))
print("columns (coset of F3^2-part) sizes histogram:", sorted(Counter(c5.values()).items()), "max", max(c5.values()))
