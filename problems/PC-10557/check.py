"""Check the elementary contour, packing and rate calculations."""
from itertools import product
from math import log
from collections import Counter

D = [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
def visit(edge, n, x, old):
    if n==0:
        return 1
    res=0
    for v in range(6):
        if v==edge^1:
            continue
        y=tuple(a+b for a,b in zip(x,D[v]))
        key=frozenset([x,y])
        if key not in old:
            res+=visit(v,n-1,y,old|{key})
    return res

def check_even():
    # Every even connected edge set in the cube has a closed Euler trail.
    V = list(product(range(2),repeat=3))
    E = [(i,j) for i in V for j in V if i<j and sum(a!=b for a,b in zip(i,j))==1]
    hist=Counter()
    for mask in range(1,1<<len(E)):
        edges = {frozenset(p) for k,p in enumerate(E) if mask>>k&1}
        count=Counter(v for z in edges for v in z)
        if any(c%2 for c in count.values()):
            continue
        remaining=edges.copy()
        stack=[next(iter(count))]
        circuit=[]
        while stack:
            a=stack[-1]
            z=next((e for e in remaining if a in e),None)
            if z is None:
                circuit.append(stack.pop())
                continue
            remaining.remove(z)
            stack.append(next(iter(z-{a})))
        if remaining:
            continue
        assert circuit[0]==circuit[-1]
        assert {frozenset(z) for z in zip(circuit,circuit[1:])}==edges
        hist[len(edges)]+=1
    return sorted(hist.items())

for i in range(6):
    assert visit(i,4,D[i],{frozenset([(0,0,0),D[i]])})==621
print("four-step extensions per orientation: 621")
print("cube components (size,count):",check_even())
print("zero-perturbation beta sufficient above",f"{log(621)/8:.9f}")
# Even discarding a b-sized margin from both sides of the gaps, patches are disjoint.
for b in [1,2,7,61]:
    for u in [b+2,20*b+2]:
        assert 40*u-28*u-2*b > 0
print("patch gap test passed")
