"""Fixed-time quadrature and independent rotated-frame checks for a qubit."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from math import sqrt, asinh, log, exp
g=1.4
p0,p1=.58,.89
def b(p): return 2*g*sqrt(p*(1-p))
def u(p,E): return sqrt((E**2 + E*sqrt(E**2+16*b(p)**2))/8)
def duration(E): return quad(lambda p:1/u(p,E),p0,p1)[0]
def test(T):
    E=brentq(lambda E:duration(E)-T,1e-9,100)
    def cost(p):
        j=u(p,E)
        assert abs(2*j*j/sqrt(b(p)**2+j*j)-E)<1e-11
        h=log(p/(1-p))/2+asinh(j/b(p))
        assert abs(g*(exp(h)*(1-p)-exp(-h)*p)-j)<1e-11
        return 2*asinh(j/b(p))
    C=quad(cost,p0,p1)[0]
    print("T=%5.2f conserved=%.8f action=%.8f"%(T,E,C))
for T in [.2,1.,4.]:test(T)
# rho is diagonal. H's ground vector is (cos(theta),sin(theta)).
for p in np.linspace(.51,.97,9):
    rho=np.diag([p,1-p])
    for theta in np.linspace(0,np.pi/2,17):
        c,s=np.cos(theta),np.sin(theta)
        d=np.outer([c,s],[-s,c])
        for h in np.linspace(.1,2,8):
            def dis(A):
                K=A.T@A
                return A@rho@A.T-(K@rho+rho@K)/2
            v=g*(exp(h)*dis(d)+exp(-h)*dis(d.T))
            logpi=2*h*d@d.T
            entropy=-np.trace(v@(np.diag(np.log(np.diag(rho)))-logpi))
            j=v[0,0]
            assert entropy+1e-11 >= 2*j*asinh(j/b(p))
print("1224 rotated-basis inequalities passed")
