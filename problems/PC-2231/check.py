"""Two-body full-block averages vs conserved-input predictions. Ring length 2 pi."""
from math import pi, atan, sqrt, cos, sin, comb
import numpy as np
from scipy.optimize import brentq

L = 2*pi
R = 80
x = np.linspace(0,L,91)
rng = np.random.default_rng(41)

def levels(c,K):
    ks = []
    bs = []
    for i in range(K):
        if c==0:
            ks.append(i)
            bs.append(sqrt((2 if i else 1)/L))
        else:
            k = brentq(lambda y:y*pi-atan(c/(2*y))-pi*i if y else -pi/2,
                       i,i+.5,xtol=1e-14)
            ks.append(k)
            bs.append(abs(cos(k*pi))/sqrt(.5*L+sin(k*L)/(2*k)))
    return np.array(ks),np.array(bs)

def autoc(k):
    t = k[:,None]
    return ((L-x)*np.cos(t*x)+np.sin(t*(L-x))/t +
            x*np.cos(t*(L-x))+np.sin(t*x)/t)/(L+np.sin(t*L)/t)

def weights(c,cp,k,b,rho):
    v,h = levels(cp,R)
    r = (c-cp)*h[:,None]*b/(k**2-v[:,None]**2)
    p = ((r@rho)*r).sum(axis=1).real
    return v,h,p

def test(c,rho,sigma):
    k,b=levels(c,3)
    v,h,Q=weights(c,0,k,b,rho)
    u,w,P=weights(c,c/2,k,b,rho)
    parity = sigma*(1-Q[0])
    # The reference forms the degenerate signed-momentum block explicitly.
    A=autoc(u)
    direct=(P@A + Q@np.cos(v[:,None]*x))/2
    cross=np.full_like(x,.5*Q[0],dtype=complex)
    for i in range(1,R):
        mat=Q[i]*np.array([[1,sigma],[sigma,1]])/2
        state=np.exp(-1j*v[i]*np.array([[1],[-1]])*x)
        cross+=.5*np.sum(state*(mat@state),axis=0)
    # Prescription only sees five probabilities and parity.
    def den(t):
        return np.prod(k**2-np.array(t)[...,None],axis=-1)**2
    at=np.r_[v[:3]**2,u[:2]**2]
    val=np.r_[Q[:3]/(c*h[:3])**2,P[:2]/(c*w[:2]/2)**2]*den(at)
    coeff=np.polynomial.polynomial.polyfit(at,val,4)
    def recover(y,a):
        return a*a*np.polynomial.polynomial.polyval(y*y,coeff)/den(y*y)
    q,p=recover(v,c*h),recover(u,c*w/2)
    s=parity/(1-Q[0])
    left=(p@A+q@np.cos(v[:,None]*x))/2
    inter=.5*(q[0]+q[1:]@(np.cos(2*v[1:,None]*x)+s))
    err=max(abs(left-direct).max(),abs(inter-cross).max())
    missing=max(1-Q.sum(),1-P.sum())
    assert 0<=missing<k[2]**2/R**2
    return err,missing,.5*abs(parity)

for c in [1.,3.,8.]:
    cases=[np.diag([1.,0.,0.]),np.eye(3)/3]
    for d in [1,2,3]:
        B=rng.normal(size=(3,d))+1j*rng.normal(size=(3,d))
        mat=B@B.conj().T
        cases.append(mat/mat.trace())
    err,tail,loss=np.max([test(c,rho,s) for rho in cases
                            for s in [-1.,.35,1.]],axis=0)
    assert err<2e-9
    print(f"c={c:g} cases=15 max curve error <2e-9, missing probability <{tail*1.01:.2e}, max coherence shift {loss:.4f}")
# Independent check of the Fock calibration by enumerating all terms of
# c' sum a^+_i a^+_j a_l a_k / L in the three populated modes.
def apply(occupancy,ops):
    a=list(occupancy)
    amp=1.
    for i,d in ops:
        if d==1:
            a[i]+=1
        if a[i]==0:
            return (),0.
        amp*=sqrt(a[i])
        if d==-1:
            a[i]-=1
    return tuple(a),amp
from itertools import product
for N in [3,4,7,11]:
    AB=[(0,N,0),(1,N-2,1)]
    V=np.zeros((2,2))
    for b,o in enumerate(AB):
        for i,j,k,l in product(range(3),repeat=4):
            if i+j!=k+l:
                continue
            out,amp=apply(o,[(k,-1),(l,-1),(i,1),(j,1)])
            if out in AB:
                V[AB.index(out),b]+=amp
    assert abs(V[0,1]-2*sqrt(N*(N-1)))<1e-12
    H=np.diag([0.,2.])+V/L
    p,r,s=.4,-.2,.6
    a=p*H[1,1]+(1-p)*H[0,0]+2*r*H[0,1]
    t=1-2*p/N
    q=(1-t)*s
    b=N*(1-t)/2
    assert abs(b-p)+abs((a-b*H[1,1]-(1-b)*H[0,0])/(2*H[0,1])-r)+abs(q/(1-t)-s)<1e-12
    print("N",N,"Fock calibration OK")
