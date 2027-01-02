"""Geometry of the two-slice contractions. Spatial paths carry a slice tag."""
from collections import Counter
from itertools import product
from upper import P, six, edge, step, incident, origin, inverse, relabel

eight = [(1,2,-1,3,-1,-2,1,-3), (1,2,-1,3,1,-2,-1,-3),
         (1,2,-1,3,4,-2,-4,-3)]


def shape(w):
    return min(relabel(a[i:]+a[:i]) for a in (w, inverse(w)) for i in range(len(w)))


names = {shape(w): label for w, label in zip([P]+six[1:]+eight, "pbsoat")}
assert len(names) == 6


def adj(path):
    return tuple((-d,z) for d,z in reversed(path))


def classify(path):
    if not path:
        return "I"
    # Complete the path by moving in time at each layer transition.
    last = path[-1][1]
    w = []
    for d, now in path:
        if now != last:
            w.append(4*(now-last))
        w.append(d)
        last = now
    x = origin
    spatial = set()
    for d in w:
        if abs(d) != 4:
            spatial.add(edge(x,d))
        x = step(x,d)
    assert x == origin
    if len(w) == 10:
        assert len(spatial) == 8
        m = Counter(f for e in spatial for f in incident(e))
        assert sum(n*(n-1)//2 for n in m.values()) <= 16
        return "T"
    return names[shape(tuple(w))]


def word(j,z):
    return tuple((d,z) for d in (1,j,-1,-j))


def split(face,i,flip):
    return face[:i+flip], face[i+1-flip:]


def check_geometry():
    hist = Counter()
    for j,k in product((-3,-2,2,3), repeat=2):
        X,Y = word(j,0),word(k,1)
        for i in range(4 if j == k else 1):
            for f,g in product((0,1),repeat=2):
                # Contract around two holes. The second word is adjointed
                # precisely when the two derivative terms have equal type.
                left,right = split(X,i,f)
                start,end = split(Y,i,g)
                if f == g:
                    start,end = adj(end),adj(start)
                pair = ''.join(sorted((classify(right+start), classify(end+left))))
                if i in (1,2):
                    predicted = ("bp","bs","bs","ab")
                else:
                    detour = "a" if k == j else ("o" if k == -j else "t")
                    predicted = ("I"+detour,"bp","bp","Tp")
                assert pair == predicted[2*f+g], (j,k,i,f,g,pair)
                hist[pair] += 1
    assert sum(hist.values()) == 112
    for length in range(5):
        for start in range(5-length):
            for j in (-3,-2,2,3):
                x,y = [word(j,z)[start:start+length] for z in (0,1)]
                assert classify(x+adj(y)) == "IpbaT"[length]
    print("112 first-order products", sorted(hist.items()))
    print("All contiguous two-slice run shapes verified.")
