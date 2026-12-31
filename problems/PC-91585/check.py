from fractions import Fraction as F
from math import comb, factorial

def pair(n):
    return factorial(2*n)//(2**n*factorial(n))
def rise(a,n):
    p=F(1)
    for j in range(n):
        p*=a+j
    return p
cnt=0
for l in range(13):
    for r in range(l,16):
        M=[comb(2*l,2*j)*comb(2*r,2*j)*factorial(2*j)*pair(l-j)*pair(r-j) for j in range(l+1)]
        assert sum(M)==pair(l+r)
        f=F(4*l*r,2*(l+r)-1)
        w=2*f*(f-1)/(2*(l+r)-3)
        assert sum(2*j*m for j,m in enumerate(M))==f*sum(M)
        assert sum((2*j-f)**2*m for j,m in enumerate(M))==w*sum(M)
        for j,x in enumerate(M):
            a=rise(-l,j)*rise(-r,j)/(rise(F(1,2),j)*factorial(j))
            assert F(x,M[0])==a
            b=sum((-1)**j*rise(-l,h)*rise(r+F(1,2),h)*comb(l-h,j-h)/(rise(F(1,2),h)*factorial(h)) for h in range(j+1))
            assert b==a
        cnt+=1
print(cnt,"even pool pairs checked with exact coefficients")
