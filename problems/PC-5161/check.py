"""Exact checks of the interval count and resonance via rational Jacobi matrices."""
from fractions import Fraction as F
from math import comb

# Terms are single-cell and two-cell. State length h has h singletons,
# h-1 internal bonds and 2 exterior bonds, the latter always weak.
for eps in (F(1),F(1,1000)):
    row={1:F(1)}
    for n in range(1,15):
        nxt={}
        for h,a in row.items():
            nxt[h]=nxt.get(h,F(0))+a*(h+(h-1)*eps)
            nxt[h+1]=nxt.get(h+1,F(0))+2*eps*a
        row=nxt
        for r in range(n+1):
            assert row[r+1]<=comb(n,r)*(2*eps)**r*(2*(1+r))**(n-r)
    print("eps",eps,"weight at depth 14",float(sum(row.values())))

# Jacobi wall model. Prove that endpoint vector is cyclic by exact
# elimination of the Krylov matrix (basis vectors as columns).
for L in [3,8,12]:
    h=F(1,10)
    v=[F(i==0) for i in range(L+1)]
    det=F(1)
    for j in range(L+1):
        assert v[j]==h**j and not any(v[j+1:])
        det*=v[j]
        v=[i*x+h*((v[i-1] if i else 0)+(v[i+1] if i<L else 0))
           for i,x in enumerate(v)]
    assert det==h**(L*(L+1)//2)
    print("wall length",L,"Krylov determinant",det)
