"""Exact geometric identities for the low-temperature estimate."""
from fractions import Fraction as Q
from itertools import combinations,product

def moments(X):
    d2 = [sum((a-b)**2 for a,b in zip(x,y)) for x,y in combinations(X,2)]
    return [sum(Q(1,r**(s//2)) for r in d2) for s in (6,8,12,14)]

def scaled_trace(X):
    b,d,a,c = moments(X)
    t=b/(2*a)
    assert 4*(a-b)+b*b/a == (2*a-b)**2/a
    assert c*b >= a*d
    # Divide the trace by the common inverse eighth power of the dilation.
    trace=8*(132*t*c-30*d)
    assert trace>=8*36*d
    return trace/d

pts=list(product(range(2),repeat=3))
test=[scaled_trace(X) for m in range(2,9) for X in combinations(pts,m)]
print("cube subsets",len(test),"least scaled trace ratio",min(test))

# Average loss under grid cutting with integer sites and uniform shifts.
for L in range(1,8):
    for p in ((1,1,1),(2,0,0),(2,3,1),(0,1,0)):
        cut=sum(any(a+x>=L for a,x in zip(q,p)) for q in product(range(L),repeat=3))
        assert cut*L <= sum(p)*L**3
        assert (cut*L)**2 <= 3*sum(x*x for x in p)*L**6
    for m in range(1,200):
        assert max(Q(m,L**3),Q(1,m))**2>=Q(1,L**3)
print("shifted cuts and two packing alternatives passed")
