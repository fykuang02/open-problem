from fractions import Fraction as F
from itertools import product
edges=[(0,1),(1,2),(2,3),(3,0),(0,2)]
m=len(edges)
links=[tuple(s[i]*s[j] for i,j in edges) for s in [(1,)+t for t in product((-1,1),repeat=3)]]
T,h=F(7,4),F(1,2)
def d(s,u):return F(sum(a!=b for a,b in zip(s,u)),m)
def dot(J,u):return sum(a*b for a,b in zip(J,u))
for e in range(m):
    J=[F(2**j,9) if j!=e else 0 for j in range(m)]
    val={k:max(dot(J,u) for u in links if u[e]==k) for k in (-1,1)}
    a=(val[-1]-val[1])/2
    for k in (-1,1):
        observed=set()
        for w in (F(1,17),F(1,5),F(3,2)):
            J[e]=a+k*w
            s=max(links,key=lambda u:dot(J,u))
            def D(u):return (dot(J,s)-dot(J,u))/2
            V=[u for u in links if u[e]!=k]
            assert s[e]==k and min(map(D,V))==w
            A=max(T*d(s,u)-D(u)+w for u in V)
            observed.add(A)
            assert max(T*d(s,u)-D(u) for u in links)>=A-w
            for u in V:
                if D(u)<=(T+h)*d(s,u): assert w<=A+h*d(s,u)
        assert len(observed)==1
print("5 bonds, 10 sides and 30 exact sweep points checked")
