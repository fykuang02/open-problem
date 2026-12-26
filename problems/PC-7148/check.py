"""Equilibrium single-bond integration and local resistance tests."""
import numpy as np
from scipy.integrate import quad

for T,K,b,g in [(1.,1.,1.,1.),(.7,1.,.03,.4),(1.5,.8,2.,1.4)]:
    V=lambda r:K*r*r/2+b*r**4/4
    F=lambda r:K*r+b*r**3
    C0=lambda r:K+3*b*r*r
    Q=lambda f:quad(lambda r:np.exp(-V(r)/T)*f(r),0,np.inf,epsabs=2.e-11,epsrel=2.e-11)[0]
    Z=Q(lambda r:1.)
    E=lambda f:Q(f)/Z
    C=E(C0)
    assert abs(C*T-E(lambda r:F(r)**2))<2.e-9
    V2=E(lambda r:(C0(r)-C)**2)
    psi=lambda r:C0(r)-C
    dp=lambda r:6*b*r
    for r,p,q in [(.1,.4,.7),(1.2,-2.,1.),(-1.1,.7,-2.1)]:
        G=T*(-2*F(r)*psi(r)+(p*p+T-p*q)*dp(r)+2*g*p*psi(r))
        dG=T*((2*p-q)*dp(r)+2*g*psi(r))
        w=-2*p*F(r)*psi(r)+(p-q)*(p*p-T)*dp(r)+2*g*(p*p-T)*psi(r)
        assert abs((p*G/T-dG)-w)<1.e-10
    M=E(lambda r: F(r)*(-2*F(r)*psi(r)+2*T*dp(r)))/(C*T)
    assert abs(M+2*V2/C)<1.e-10
    def pair(a,da,c,dc):
        return T*T*E(lambda r:4*(F(r)*a(r)-T*da(r))*(F(r)*c(r)-T*dc(r))+3*T*T*da(r)*dc(r)+4*g*g*T*a(r)*c(r))
    local=8*g*T**3*V2**2/(C*C*pair(psi,dp,psi,dp))
    trials=[(lambda r,l=l:r**l,lambda r,l=l:l*r**(l-1)) for l in (0,2,4,6)]
    gram=np.array([[pair(*a,*c) for a in trials] for c in trials])
    vec=np.array([2*E(lambda r:(1-C0(r)/C)*a(r)) for a,_ in trials])
    bounds=[2*g*T**3*vec[:m]@np.linalg.solve(gram[:m,:m],vec[:m]) for m in (2,3,4)]
    assert min(np.diff([0.,local]+bounds))>-1.e-10
    print("beta, base, local excess, polynomial excess",*(format(x,'.8g') for x in [b,2/g+2*g/C,local]+bounds))
