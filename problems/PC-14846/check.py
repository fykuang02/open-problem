"""Small Fourier-block and heat-kernel tests, independent of continuum inputs."""
from fractions import Fraction as F
from math import pi,exp
from cmath import exp as cexp
from itertools import product
for L,n in [(2,3),(4,3),(4,4)]:
    P=L*n
    sites=list(product(range(-n,n+(L==4)),repeat=2))
    spins=[1 if (x*x+3*y+x*y)%7<3 else -1 for x,y in sites]
    def coeff(k,l):
        return n**(-15/8)*sum(q*cexp(-2j*pi*(x*k+y*l)/P)
                              for q,(x,y) in zip(spins,sites))
    target=P*P*len(sites)*n**(-15/4)
    for m,v in [(0,0),(1,-1),(-2,3)]:
        B=range(-P//2,P//2)
        norm=sum(abs(coeff(k+P*m,l+P*v))**2 for k,l in product(B,repeat=2))
        assert abs(norm-target)<1e-9
    print("period, sites, block energy",P,len(sites),round(target,8))
# 2 by 2 free square with a ghost coupled to two sites, then fixed to +.
sites=list(product(range(2),repeat=2))
K=[[exp(-sum((a-b)**2 for a,b in zip(x,y))) for x in sites] for y in sites]
z=e=e2=0
for q in product((-1,1),repeat=4):
    w=exp(.41*(q[0]+q[2]+(q[0]+q[3])*(q[1]+q[2])))
    Q=sum(K[i][j]*q[i]*q[j] for i,j in product(range(4),repeat=2))
    z+=w
    e+=w*Q
    e2+=w*Q*Q
ratio=e2*z/e**2
assert 1<=ratio<=3
print("fourth moment ratio",round(ratio,8))
for s in (F(1,8),F(1,4),F(1,2),F(3,4)):
    p=F(7,4)/(2-2*s)
    assert 2*s-F(1,4)+(1-p)*(2-2*s)==0
    print("s, transition power eta=a^p",s,p)
print("tests passed")
