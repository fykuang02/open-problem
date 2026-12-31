"""Check the ordered-minor bound for a rhombic mesh by rational elimination."""
from fractions import Fraction as F
from itertools import product
def det(A):
    z=F(1)
    for j in range(len(A)):
        a=A[j][j]
        assert a>0
        z*=a
        for i in range(j+1,len(A)):
            w=A[i][j]/a
            A[i]=[x-w*y for x,y in zip(A[i],A[j])]
    return z
for L in (3,4,5):
    sites=sorted(product(range(L),repeat=2),key=sum)
    n=len(sites)
    E=[]
    for i,(x,y) in enumerate(sites):
        for dest,v in [((x+1,y),(F(1),F(0))),((x,y+1),(F(9,41),F(40,41)))]:
            if dest not in sites:continue
            j=sites.index(dest)
            assert j>i
            row=[F(0)]*(2*n)
            row[2*i:2*i+2]=v
            row[2*j:2*j+2]=[-a for a in v]
            E.append(row)
    eps=F(1,8*n*n)
    vol2=det([[sum(x*y for x,y in zip(r,s))+(eps**2 if i==j else 0)
               for j,s in enumerate(E)] for i,r in enumerate(E)])
    bound2=F(40,41)**(2*(L-1)**2)
    assert vol2>=bound2
    print(L,len(E),(L-1)**2,"two-row blocks, squared bound",round(float(bound2),8))
