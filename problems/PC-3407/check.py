"""Local algebra and two numerical quadrature tests. Python, NumPy and SciPy."""
import math
import numpy as np
from scipy.integrate import quad
rng=np.random.default_rng(871)
for i in range(50):
 r=rng.normal(size=3)
 r*=rng.random()/np.linalg.norm(r)
 s=r@r
 H=np.eye(3)-np.outer(r,r)
 f=np.cross(rng.normal(size=3),r)
 assert abs(2*r@(f-r)+np.trace(H@H.T)-(1-s)*(3-s))<1e-12
 z=r[2]
 assert abs(np.cross(np.cross(r,[0.,0.,1.]),r)[2]-(s-z*z))<1e-12
assert sum((2*i+1)*math.exp(-i*(i+1))for i in range(1,30))<.42
print('50 radial identities and Hamiltonian drifts, spherical sum check passed')
c=-.2
for k in (10,30,80):
 d=1-c
 def F(x):return k*(x-c)**2
 def A(x):return quad(lambda y:math.exp(F(y)-F(1.)),x,1,epsabs=1e-14)[0]
 mass=A(-1.)
 leak=quad(lambda z: (1-z)/2*math.exp(F(z)-F(1.)), -1,1)[0]/mass
 u=quad(lambda z:math.exp(-F(z))*A(z)/(1-z*z),c,1,epsabs=1e-14)[0]
 ratio=u*4*d*(1-c*c)*k**1.5/math.sqrt(math.pi)
 print('k',k,'rescaled leakage %.5f residence %.5f'%(4*k*d*leak,ratio))
 assert .94<ratio<1.2 and .98<4*k*d*leak<1.15
