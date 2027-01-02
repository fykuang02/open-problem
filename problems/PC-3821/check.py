"""Numerical cross-checks for the integrated slice estimate."""
import math
import numpy as np
from itertools import combinations

# The k=1 and k=2 pre-Jacobian bounds have a test with closed Gaussian integrals.
# A=D=exp(-|x|^2/2). Compute the space-time product analytically and
# compare its L^k norm against the intermediate bound using the actual angles.
rng=np.random.default_rng(3821)
for d in (2,3):
    for k in range(1,d):
        ratios=[]
        for _ in range(500):
            n=rng.normal(size=d)
            n/=np.linalg.norm(n)
            u=rng.normal(size=d)
            a=n*np.dot(n,u)
            b=u-a
            M=np.dot(a,a)+np.dot(b,b)
            # integral exp(-|x|²-(a+b)·x t - M t²/2)
            det=1-np.dot(u[:k],u[:k])/(2*M)
            true=math.sqrt(2*math.pi/M)*math.sqrt(math.pi/k)*det**(-.5/k)
            perp=np.linalg.norm(a[k:])*np.linalg.norm(b[k:])
            length=np.linalg.norm(a)*np.linalg.norm(b)
            top=(2*math.pi/(k+1))**((k+1)/2)/math.sqrt(perp)
            line=math.sqrt(2*math.pi/length)
            upper=(top*line**(k-1))**(1/k)
            ratios.append(true/upper)
        assert max(ratios)<1+1e-10
        print('dimension, slice, largest ratio',d,k,round(max(ratios),6))

# Remove the two square root singularities in representative one-variable bounds.
z=(np.arange(40000)+.5)/40000
for R in (1,10,100,1000,10000):
    ang=(math.pi/6)*z*z
    theta=np.mean(2*(math.pi/6)*z/np.sqrt(np.sin(ang))/(1+(R*np.sin(ang))**2))
    ang=(math.pi/4)*z*z
    omega=np.mean(2*(math.pi/4)*z*np.sqrt(2/np.sin(2*ang))*np.exp(-(R*ang)**2/8))
    val=theta*omega*(1+R)
    print('R, rescaled angular product',R,round(val,6))
    assert 0<val<20
for degree in (1,2,3):
    for ids in combinations(range(1,13),degree+1):
        det=np.linalg.det(np.vander(ids,increasing=True))
        assert abs(det-math.prod(b-a for a,b in combinations(ids,2)))<1e-6
print('Vandermonde tests passed')
