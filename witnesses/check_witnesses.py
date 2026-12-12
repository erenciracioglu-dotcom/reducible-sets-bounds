"""Check every witness in witnesses.json: points distinct and in range, the stated order valid,
and the set reducible by the peeling test.  Standard library only.  Usage: python3 check_witnesses.py"""
import json, itertools, os, sys

def decode(entry):
    g = entry["group"]
    if "points" in entry:
        return g, [tuple(p) for p in entry["points"]]
    pts = []
    for i in entry["indices"]:
        c = []
        for m in g:
            c.append(i % m); i //= m
        pts.append(tuple(c))
    return g, pts

def is_mid(g, m, u, w):   # 2m = u + w componentwise
    return all((2 * m[k] - u[k] - w[k]) % g[k] == 0 for k in range(len(g)))

def blocked(g, p, S):     # p is the midpoint of two distinct elements of S (other than p)
    return any(is_mid(g, p, u, w) for u, w in itertools.combinations([q for q in S if q != p], 2))

def peel(g, pts):
    rest = list(pts)
    while rest:
        free = [p for p in rest if not blocked(g, p, rest)]
        if not free: return False
        rest.remove(free[0])
    return True

here = os.path.dirname(os.path.abspath(__file__))
data = json.load(open(os.path.join(here, "witnesses.json")))
ok_all = True
for name, e in data.items():
    if name.startswith("_"): continue
    g, pts = decode(e)
    ok = len(set(pts)) == len(pts) and all(0 <= p[k] < g[k] for p in pts for k in range(len(g)))
    if e["order"] == "growth":
        ok = ok and all(not blocked(g, pts[i], pts[:i]) for i in range(len(pts)))
    elif e["order"] == "removal":
        ok = ok and all(not blocked(g, pts[i], pts[i:]) for i in range(len(pts)))
    ok = ok and peel(g, pts)
    print(f"{name:18s} group {'x'.join(map(str, g)):8s} size {len(pts):3d}  {'OK' if ok else 'FAILED'}")
    ok_all &= ok
sys.exit(0 if ok_all else 1)
