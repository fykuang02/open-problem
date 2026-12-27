"""Check bounds and moment identities for fixed k using Gaussian quadrature."""
from math import factorial
from fractions import Fraction as F
import numpy as np

const = 15*sum(w*factorial(n)*8**(n+1) for w,n in [(1,2),(2,3),(1,4)])
print('log comparison coefficient',const)
assert const == 12549120
R = 10**16
m1,m2 = F(3,2*R**2),F(15,4*R**4)
A,B = 1-m1+m2/4,F(4,3)-m1
main = (F(9,2)*B-1-A)/4
assert main > F(99,100)
assert const**4*F(2,R**2) < F(49,100)**4
print('conservative lower bound at cutoff exceeds 1/2')
nodes, weights = np.polynomial.hermite.hermgauss(44)
x,p = 2*nodes[:,None],2*nodes[None,:]
w = weights[:,None]*weights[None,:]/np.pi
for k in (0.125,0.5,1.,2.):
    y,t,h = k**2,k*p,k*x
    H,a,lam = 1+y/4,1-y/2,.75
    T = h*h/16-y/8
    J = (np.exp(-y/4)*((H**2+lam**2*t*t+lam*y/2+T)*np.cosh(t/2)
         -2*lam*H*t*np.sinh(t/2))-(a*a+lam**2*t*t+lam*y/2-T))
    got = np.array([np.sum(w*J*f) for f in [1.,x*x,p*p,x*p]])
    # In the k direction the initial Wigner momentum variance is 3/2.
    expected = np.array([0.,y,y*(a*a+(y-4*a)*1.5),0.])
    assert np.max(abs(got-expected)) < 1e-11
    print('k',k,'mass, X, P, S rates',expected.tolist(),'verified')
