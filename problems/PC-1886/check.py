"""Covariance and time-integral checks for the Gaussian benchmark."""
import numpy as np
from math import exp

def example(L,rho,rate):
    points=np.indices((L,L)).reshape(2,-1).T
    m=len(points)
    C=(1-rho)*np.eye(m)+rho*np.ones((m,m))
    G=np.linalg.inv(C)
    A=np.linalg.cholesky(C)
    assert np.allclose(A.T@G@A,np.eye(m))
    distances=np.linalg.norm(points[:,None]-points[None,:],axis=-1)
    xi4=np.sqrt(np.sum(C**2*distances**2)/np.sum(C**2))
    R=L/3
    B=np.zeros_like(C)
    for i in range(m):
        ext=np.flatnonzero(distances[i]>=R)
        k=len(ext)
        assert k>0
        B[i,ext]=rho/(1+(k-1)*rho)
    assert np.allclose(((np.eye(m)-B)@C)[distances>=R],0)
    Cpred=B@C@B.T
    v=np.mean(np.diag(Cpred)**2)
    assert v>=rho**4-1e-12
    chi_p=np.sum(Cpred**2)/m
    assert chi_p>=m*rho**6-1e-12
    chi=np.sum(C*C)/m
    assert np.isclose(chi,1+(m-1)*rho**2)
    t=1/rate
    a=1-exp(-rate*t)
    F=(1-exp(-2*rate*t))/(2*rate*t)
    s,w=np.polynomial.legendre.leggauss(36)
    s=t*(1+s)/2
    w=w/2
    d=np.exp(-rate*(t-s))-np.exp(-rate*s)
    m_p=sum(w*np.exp(-2*rate*s))*np.trace(G@C@B.T@B@C)/m
    m_i=sum(w*(d**2-a**2*np.exp(-2*rate*s)))*np.trace(G@C@C)/m
    assert np.isclose(m_p,F*np.trace(Cpred)/m)
    assert np.isclose(m_i,(2-a*a)*F-2*exp(-rate*t))
    chi_i=(4*a*a-a**4)*chi
    bound=t/2*(m_p**2/chi_p+m_i**2/chi_i)
    var_y=2*sum(w*(1-s/t)*np.exp(-2*rate*s))
    eta=1/(2*rate)
    assert 0<bound<=t/2*var_y<=eta
    return (L,rate,xi4,v,chi_p,chi_i,bound,eta)
print('L, lambda, pair rms range, q, chi_P, chi_I, projected bound, viscosity')
for L in (2,4,8,12):
    for rate in (1.,.1):
        print(*('%.7g'%x for x in example(L,.6,rate)))
