from fractions import Fraction as Q
from math import comb,factorial as fac
def tri(m,abc):
    p=Q(m**m,fac(m+1))
    for a in abc:
        n=m-a
        p*=Q(fac(n)*a**a,n**n*fac(a))
    return p
def tet(k):
    return Q(2,3)**(2*k)*Q(fac(k)**2,fac(2*k+1))*sum(comb(k,j)**2*comb(2*j,j) for j in range(k+1))
assert Q(32,27)*(1-Q(13,24*7))**2>1
for k in range(3,26):
    m=2*k
    abc=tuple((m+i)//3 for i in range(3))
    p=tri(m,abc)
    assert p>tet(k)
    assert p==min(tri(m,(a,b,m-a-b)) for a in range(m+1) for b in range(m-a+1))
    if k<=6:print(k,'missing multiplicities',abc,'exact gap',p-tet(k))
print('integer simplex and strict gaps checked through k=25')
