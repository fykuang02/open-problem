"""Quadrature on the exact one-triangle event, plus a disk geometry check."""
from math import pi,sin,cos,asin,exp,sqrt
Z=3*pi/16
def f(a):
    return pi*sin(a)**2/2-a+sin(a)*cos(a)
def cap(a):
    n=40000
    # Integrate radial strips in the exterior part above the chord.
    c=cos(a);s=sin(a)
    return 2*s/n*sum(c+s*sqrt(1-((i+.5)/n)**2)-sqrt(1-(s*(i+.5)/n)**2) for i in range(n))
for a in (.1,.6,1.4):
    assert abs(f(a)-cap(a))<1e-7
def w(a,h):
    return sin(a)*cos(a*h)*cos(a*(1-h))
def single(z,rho,n=120):
    total=0
    for i in range(n):
        h=(i+.5)/n
        l,r=0,z
        for _ in range(55):
            mid=(l+r)/2
            if 2*w(mid,h)<z:l=mid
            else:r=mid
        # Midpoint rule with Richardson extrapolation below.
        for j in range(n):
            a=(j+.5)*r/n
            S=f(a)+f(pi/2-a*h)+f(pi/2-a*(1-h))
            total+=r*a*w(a,h)*exp(-rho*S)
    return total*3/(n*n*Z)
for rho in (.5,2,6):
    for z in (.02,.005,.001):
        prob=(4*single(z,rho,200)-single(z,rho,100))/3
        v=(prob/z**3-2/(3*pi))/z
        print('rho, z, single fourth coefficient, prediction',rho,z,round(v,7),round(-rho/(2*pi),7))
    assert abs(v+rho/(2*pi))<.005
