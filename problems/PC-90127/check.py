"""Exact checks on a base of two vertices with seven parallel bonds."""
from fractions import Fraction as Q

degree = 7
q = Q(1,2)  # tanh J
# Positive tangent addition up to the first crossing of pi/2.
def add(a,b):
    if a is None or b is None or a*b >= 1:
        return None
    return (a+b)/(1-a*b)

def star(x, extra_leaf):
    a = x
    for i in range(degree):
        y = add(x,q*x) if extra_leaf and i==0 else x
        a = add(a,None if y is None else q*y)
    return a

for j in range(1,1000):
    x = Q(j,1000)
    if star(x,True) is None and star(x,False) is not None:
        # Base partition function is proportional to cos(2t)+exp(-2dJ).
        assert (1-x*x)/(1+x*x)+((1-q)/(1+q))**degree>0
        print("tan t(P+leaf) <= ",x," < tan t(P), tan t(base)",sep="")
        break
else:
    raise AssertionError

# Complete the depth-R labelled nonbacktracking tree to a finite lift.
for R in range(1,5):
    nodes = {(): (0,0)}
    count = [1,0]
    partial = [dict() for _ in range(degree)]
    frontier = [()]
    for depth in range(R):
        new = []
        for path in frontier:
            side,a = nodes[path]
            for edge in range(degree):
                if path and path[-1]==edge:
                    continue
                child = path+(edge,)
                b = count[1-side]
                count[1-side] += 1
                nodes[child] = (1-side,b)
                new.append(child)
                u,v = (b,a) if side else (a,b)
                assert u not in partial[edge]
                partial[edge][u] = v
        frontier = new
    sheets = max(count)
    labels = set(range(sheets))
    for matching in partial:
        assert len(set(matching.values()))==len(matching)
        matching.update(zip(sorted(labels-set(matching)), sorted(labels-set(matching.values()))))
        assert set(matching)==set(matching.values())==labels
    for path,(side,a) in nodes.items():
        if path:
            _,b = nodes[path[:-1]]
            u,v = (b,a) if side else (a,b)
            assert partial[path[-1]][u]==v
    assert len(set(nodes.values()))==len(nodes)
    print("R",R,"nodes",len(nodes),"sheets",sheets)
print("PASS")
