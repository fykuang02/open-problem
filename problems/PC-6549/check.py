import math as m
import numpy as np
assert m.sqrt(m.pi)*m.exp(-2e-6)/m.sqrt(2)>1.23
assert m.sqrt(m.pi)<1.8 and 2*3**.00001<2.1
assert m.sqrt((4.2/m.pi)**.5/(.5*1.23))<1.5
assert 2-2**.4999995<.59
mass=(1-m.exp(2.7*6-17.28))**2*m.exp(-2.7*.59*6)
assert mass>3e-5 and mass-m.exp(-12.5)-1e-6>2e-5
factor=1.6e-6*2*.01**1e-6/1e-6
assert factor>3
print("common event lower bound %.10f"%(mass-m.exp(-12.5)-1e-6))
print("limiting contradiction factor %.8f"%factor)
# Check the Lorentzian inequality for a finite matrix with clustered eigenvalues.
from scipy.integrate import quad
rng=np.random.default_rng(6549)
Q=np.linalg.qr(rng.normal(size=(12,12)))[0]
lam=np.linspace(-.015,.015,12)
H=(Q*lam)@Q.T
w,U=np.linalg.eigh(H)
p=U**2
lhs=(p[:,abs(w)<.006]**2).sum()
for eta in [.002,.0004]:
    def fn(x):
        a=p@(eta/((x-w)**2+eta**2))
        return eta*np.dot(a,a)
    rhs=quad(fn,-.009,.009,points=w[abs(w)<.009],limit=500,epsabs=1e-10)[0]/(.5+m.pi/4)
    assert lhs<=rhs
    print("window bound OK, eta",eta)
