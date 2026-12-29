from itertools import product
from math import exp, cosh, erfc, sqrt, pi, isclose

edges = [(0,1),(1,2),(2,3),(3,0),(1,4),(4,5),(5,2)]
states = [(1,)+s for s in product((-1,1),repeat=5)]
prod = [tuple(s[i]*s[j] for i,j in edges) for s in states]
def marks(J):
    H = [sum(-u*v for u,v in zip(J[1:],t[1:])) for t in prod]
    a,b = [min((h,k) for k,h in enumerate(H) if prod[k][0]==z) for z in (1,-1)]
    C = (a[0]-b[0])/2
    D = tuple(s*t for s,t in zip(prod[a[1]],prod[b[1]]))
    return C,D
def active(J):
    return min(range(len(prod)),key=lambda k:-sum(u*v for u,v in zip(J,prod[k])))
def phi(x):
    return exp(-x*x/2)/sqrt(2*pi)
count=0
for signs in product((-1,1),repeat=6):
    tail=[s*2**(-i-1) for i,s in enumerate(signs)]
    for q in (0.001,0.33,1.1):
        J=[q]+tail
        C,D=marks(J)
        rev=[-q]+tail
        assert marks(rev)==(C,D)
        assert (active(J)!=active(rev))==(abs(C)<q)
        assert marks([v if 0 not in e else -v for e,v in zip(edges,J)])==(-C,D)
        for f in (-3,-0.2,0,0.05,1,4):
            avg=(phi(C+f)+phi(C-f))/2
            assert isclose(avg,phi(C)*exp(-f*f/2)*cosh(f*C),rel_tol=1e-12)
            assert avg+1e-14>=phi(f)*erfc(abs(C)/sqrt(2))
            count+=1
print('two adjacent squares, 64 environments, 3 root strengths')
print('threshold, gauge and density tests passed:',count)
