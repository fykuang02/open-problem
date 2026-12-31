from fractions import Fraction as F
from itertools import permutations
from math import exp, sqrt, factorial

def det(a):
    n=len(a)
    if n==1:return a[0][0]
    return sum((-1)**i*a[0][i]*det([r[:i]+r[i+1:] for r in a[1:]]) for i in range(n))
for N in range(2,7):
    a=[F(2+i,5) for i in range(N)]
    b=[F(2*(i+1),N*(N+1)) for i in range(N)]
    A=sum(x*y for x,y in zip(a,b))
    J=[[a[i]*((i==j)*A-b[i]*(a[j]-a[-1]))/A**2 for j in range(N-1)] for i in range(N-1)]
    prod=F(1)
    for x in a:prod*=x
    assert det(J)==prod/A**N
    assert F(29*N,N+1)-10>4
print("5 simplex determinants and averaged margins passed")
for t in (1,5,20):
    for ell in (2,8,15):
        D=sqrt(t*t+ell*ell)
        weights=[F(t,2)**(2*j)/(factorial(j)*factorial(j+ell)) for j in range(120)]
        weights=[float(w/sum(weights)) for w in weights]
        for s in (0.01,.3,.8):
            mgf=sum(p*exp(-s*(ell+2*j+1)) for j,p in enumerate(weights))
            assert mgf<exp(-D*s+D*s*s/2)
print("27 conditional-count tilt checks passed")
