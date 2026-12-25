"""Pure standard-library verification of integral bounds used in the proof."""
from fractions import Fraction as F
from math import comb

def verify(d):
    N=300
    # a_j = C(2j,j) / 4^j, m_j = E gamma^(2j)
    a=[F(comb(2*j,j),4**j) for j in range(N+1)]
    m=[v*v for v in a]
    if d==3:
        m=[F(comb(2*j,j)*sum(comb(j,r)**2 * comb(2*r,r) for r in range(j+1)),
             36**j) for j in range(N+1)]
    # m_j <= 2 (sqrt(pi*d)/4)^d j^(-d/2), using pi < 22/7
    C={2:F(79,100),3:F(91,100)}[d]
    assert C**2 > 4*(F(22*d,7*16))**d
    tail=2*C/17 if d==2 else C/N
    A=sum(x*y for x,y in zip(a,m))+tail
    B=sum(x*y for x,y in zip(a,m[1:]))+tail
    limit=F(79,100) if d==2 else F(402,1000)
    assert B<2*limit and A*B < (2*limit-B)**2
    print("d",d,"upper A, B (rounded)",float(A),float(B),"I+ below",float(limit))
    s=F(1) if d==2 else F(1,2)
    b=F(999,1000)*s*s
    j=F(9999,10000)
    assert (F(3,2)*b/j)*limit**2 < (b-F(3,1000))**2
    print("minimum spin",s,"energy margin above 3/1000")
for d in (2,3):verify(d)
print("PASS")
