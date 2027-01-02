"""Finite algebra, spherical integration and sign checks. No gap estimate."""
from fractions import Fraction as Q
from cmath import exp
from math import pi, prod
from random import Random
K=((3,2),(2,3))
B=((Q(3,5),-Q(2,5)),(-Q(2,5),Q(3,5)))
for i in range(2):
    assert sum(B[i])==Q(1,5)
    for j in range(2):
        assert sum(B[i][k]*K[k][j] for k in range(2))==(i==j)

def phi(z):
    return prod((z[a][i]-z[b][j])**K[a][b]
                for a in range(2) for b in range(a,2)
                for i in range(len(z[a])) for j in range(len(z[b]))
                if a!=b or i<j)

rng=Random(332)
for n in range(1,8):
    F=5*n+2
    assert F==3*(n-1)+2*n+5==3*n+2*(n+1)
    assert n+1-B[0][0]==Q(F,5)
    for _ in range(10):
        pts=rng.sample(range(-30,31),2*n+2)
        z=[pts[:n],pts[n:2*n]]
        x,y=pts[-2:]
        fused=phi(z)*prod((p-x)**K[a][0]*(p-y)**K[a][1]
                          for a in range(2) for p in z[a])
        assert phi([z[0]+[x],z[1]+[y]])==fused*(x-y)**2
print("70 exact column fusion identities, charges, degrees, self terms passed")

def average(center,t,eta):
    # Mobius map from the origin to center
    N=512
    s=0j
    for j in range(N):
        w=t*exp(2j*pi*j/N)
        z=(center+w)/(1-center.conjugate()*w)
        s+=1/(eta-z)
    return s/N
err=[]
for c in [.3+.4j,-.6+.05j,.1-.15j,0j]:
    for t in [.01,.03,.10]:
        err.append(abs(average(c,t,c)-c.conjugate()/(1+abs(c)**2)))
        for eta in [1+.9j,-.7-1j]:
            err.append(abs(average(c,t,eta)-1/(eta-c)))
print("max spherical circle error",max(err))
assert max(err)<1e-11

# Polynomial-frame Berry term of -B log |eta-y|^2 around y
for b in B[0]:
    for turns in [1,-1]:
        N=1024
        angle=2*pi*turns
        increments=[]
        for i in range(N):
            z=.2*exp(1j*i*angle/N)
            leg=-float(b)/z*(1j*z*angle/N)
            increments.append((.5j*(leg-leg.conjugate())).real)
        assert abs(sum(increments)-float(b)*angle)<1e-11
print("both winding signs and both pin types passed")
