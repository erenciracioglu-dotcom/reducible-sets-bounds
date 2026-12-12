# Independent check (fresh code): is the 29-set reducible in C3 x C5^2?
import itertools, sys
idx = [0,1,2,5,6,7,10,11,13,18,25,27,29,31,32,40,44,45,46,49,58,62,63,64,67,68,69,71,72]
P = [(i//25, (i//5)%5, i%5) for i in idx]
assert len(set(P)) == 29
def is_mid(m, u, w):   # m = (u+w)/2  <=>  2m = u+w
    return all((2*m[k] - u[k] - w[k]) % (3 if k == 0 else 5) == 0 for k in range(3))
rest, order = list(P), []
while rest:
    for p in rest:
        others = [q for q in rest if q != p]
        if not any(is_mid(p, u, w) for u, w in itertools.combinations(others, 2)):
            order.append(p); rest.remove(p); break
    else:
        print("STUCK with", len(rest), "points left"); sys.exit(1)
print("reducible: all 29 points removed; layer sizes", [sum(1 for p in P if p[0]==a) for a in range(3)])
print("removal order (layer,x,y):", order)
