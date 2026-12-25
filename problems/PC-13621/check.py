"""Independent Gaussian quadrature for both curvature coefficients."""
from itertools import product
from math import sqrt,pi,sinh,exp
import numpy as np
from scipy.integrate import quad

# Standard normal nodes. Exact on polynomials through degree 7.
x,w=np.polynomial.hermite_e.hermegauss(4)
w/=sqrt(2*pi)
indices=np.array(list(product(range(4),repeat=6)))
prob=w[indices].prod(axis=1)
samples=x[indices]


def check(K,b,T):
    V=lambda r: .5*K*r*r+.25*b*r**4
    moment=lambda j: quad(lambda r: r**j*exp(-V(r)/T),0,np.inf,
                          epsabs=2e-12,epsrel=2e-12)[0]
    m2=moment(2)/moment(0)
    m4=moment(4)/moment(0)
    assert abs(K*m2+b*m4-T)<1e-9
    U=.5*K*m2+.25*b*m4
    v=4*U/(K+sqrt(K*K+12*b*U))
    c=sqrt(T/m2)
    D=K+3*b*v
    raw=samples*np.array([sqrt(v/2)]*3+[sqrt(T/2)]*3)
    u0,u1,u2,Y0,Y1,Y2=raw.T
    r0=u1-u0
    r1=u2-u1
    F=lambda r: K*r+b*r**3
    p1=Y1-Y0
    p2=Y2-Y1
    expected=6*b*b*v**3+(D-c*c)*(v*D-T)
    for sign in (-1,1):
        h=sign*c*u1+Y1
        ht=sign*c*p1+F(r1)
        htt=sign*c*(F(r1)-F(r0))+(K+3*b*r1*r1)*(p2-p1)
        assert abs(prob@(2*h*ht)-sign*c*(T-v*D))<1e-10
        assert v<m2 and T<v*D
        assert abs(prob@(ht**2+h*htt)-expected)<1e-10
    stress=b*b*(prob@(r1**6+2*r1**3*r0**3))
    assert abs(stress-4.5*b*b*v**3)<1e-10 and expected>0
    bridge=exp(-2*T*3/16)*sinh(-2*T/16)
    print(f"K={K:g}, b={b:g}, T={T:g}: width^2 t^2={expected:.9f}, low-mode t^2={stress:.9f}, bridge test={bridge:.9f}")


if __name__=="__main__":
    for args in ((1,1,.25),(1,1,1),(1,1,4),(2,.5,1)):
        check(*args)
