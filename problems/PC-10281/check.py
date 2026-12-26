"""Check the polarized branch construction and a TI family."""
import numpy as np
from scipy.integrate import quad
from math import sqrt,cos,cosh,atanh
for m,u in [(.43,.01),(.13,-.7),(.6,.2),(.86,.72),(.37,.37**2)]:
    k=sqrt(m*m-u)
    M,h=max(m,k),min(m,k)
    lam=(1-abs(u)+sqrt(max(0.,(1+abs(u))**2-4*M*M)))/2
    D=lambda a,b:1-M*(a+b)+abs(u)*a*b
    x=lambda a:atanh(h*a/(1-M*a))
    z=np.linspace(0,1,2001)
    assert min(D(z,z)-lam*(1-z*z))>-1.e-10
    for a,b in ((.14,.73),(.97,.04),(.05,.18)):
        d=sum((1-abs(c)*a)*(1-abs(f)*b) for c,f in [(m+k,m-k),(m-k,m+k)])/2
        assert abs(D(a,b)-d)<1.e-12 and abs((m+k)*(m-k)-u)<1.e-12
        r=quad(lambda w:cos(.8+w*(x(a)-x(b)))/cosh(np.pi*w/2),0,30,
               epsabs=1.e-12,epsrel=1.e-12)[0]
        l=quad(lambda w:cos(.8+w*(x(a)-x(b)))/cosh(np.pi*w/2),-30,0,
               epsabs=1.e-12,epsrel=1.e-12)[0]
        assert abs(.5*(l+r)*d/sqrt(D(a,a)*D(b,b))-cos(.8))<1.e-10
    print("m u lambda",*(f"{x:.7f}" for x in [m,u,lam]))
for q in [4,5,6,8]:
    # Two cells, averaging over cuts in one whole period.
    psi=np.zeros(2**(2*q))
    for i in range(q-1):
        for j in range(q,2*q-1):
            psi[(1<<i)+(1<<j)]=1/(q-1)
    rho=np.zeros((4,4))
    for k in range(q):
        A=np.moveaxis(psi.reshape((2,)*(2*q)),[2*q-1-k,2*q-2-k],[0,1]).reshape(4,-1)
        rho+=A@A.T/q
    t=2*(q-2)/(q*(q-1))
    np.testing.assert_allclose(rho,[[1-2/q,0,0,0],[0,1/q,t/2,0],
                                    [0,t/2,1/q,0],[0,0,0,0]],atol=1.e-13)
    rho[1,2]*=2/3
    rho[2,1]*=2/3
    v=np.linalg.eigvalsh(rho.reshape((2,)*4).transpose(0,3,2,1).reshape(4,4))[0]
    assert v<0 and sqrt(2)*t*2/3<2/q
    print("q, damped min partial transpose",q,f"{v:.8f}")
