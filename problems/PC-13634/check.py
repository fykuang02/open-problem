"""Finite algebraic checks. No entropy estimation from samples."""
from fractions import Fraction as F
from itertools import product
from math import log, asin, pi

c={0:F(1)}
for j in range(1,9):
    w=4**j
    a=F(1,j+1)
    old=c.copy()
    for k,x in old.items():
        for y in (k-w,k+w):
            assert y not in c
            c[y]=x*a/2
    assert c[0]==1 and len(c)==3**j
for i,j in product(range(1,9),repeat=2):
    if i==j:continue
    x,y=4**i,4**j
    for l in (1,2,3,5,9):
        assert (c[x+y]**l+c[x-y]**l)/2==(c[x]*c[y])**l
        assert c[-x]==c[x]
print("Rational test coefficients, unique frequencies",len(c))
for j in range(1,1001):
    r=j/1000
    assert 0<=2*asin(r)/pi<=r+1.e-14
def entropy(t):
    a=(1+t**.5)/2
    return -a*log(a)-(1-a)*log(1-a)
grid=[entropy(i/500) for i in range(500)]
assert all(z<y and z-2*y+x<0 for x,y,z in zip(grid,grid[1:],grid[2:]))
print("entropy mesh passed",len(grid))
cnt=0
for j in range(1,40):
    rho=F(j,40)
    m=2*rho-1
    for fraction in (F(1,2),F(1,10),F(1,1000)):
        u=abs(m)+(1-abs(m))*fraction
        p=(1+m/u)/2
        a,b=(1+u)/2,(1-u)/2
        assert 0<p<1 and 0<b<a<1 and p*a+(1-p)*b==rho
        assert p*a*a+(1-p)*b*b-rho**2==(u*u-m*m)/4
        assert rho/a>rho and rho/a<1
        for x in (F(0),F(1,7),F(1)):
            # A convex combination of independent signs and identical signs.
            joint=x*(p*a*a+(1-p)*b*b)+(1-x)*rho*rho
            assert joint/rho**2==(joint/a**2)/(rho/a)**2
            assert joint/rho**2-1==x*(u*u-m*m)/(4*rho*rho)
            cnt+=1
print("bias and scaling checks",cnt)
