"""Finite algebra and exponent checks. No scaling extrapolation."""
from fractions import Fraction as Q
import numpy as np

def sites(s, n):
    return np.array([np.kron(np.eye(1 << a),np.kron(s, np.eye(1 << (n-1-a)))) for a in range(n)])
def shift(v,r):
    return np.roll(v,-r,axis=0)
def dot(a,b):
    return (a.conj()*b).sum(axis=(-1,-2))/a.shape[-1]
def cov(a,b):
    return dot(a[0],b).real
def jordan(a,b):
    return (a@b+b@a)/2

def ring(n,l):
    X=sites(np.array([[0,.5],[.5,0]]),n)
    Y=sites(np.array([[0,-.5j],[.5j,0]]),n)
    Z=sites(np.diag([.5,-.5]),n)
    H=sum(sum(s@shift(s,1)) for s in (X,Y,Z))
    ev,U=np.linalg.eigh(H)
    V=U.conj().T
    Om=ev[:,None]-ev[None,:]
    w=np.convolve(np.ones(l)/l,np.ones(l)/l)
    def smooth(a):
        return sum(v*shift(a,r) for r,v in enumerate(w))
    x,y=smooth(X+shift(X,1)),smooth(Y+shift(Y,1))
    jx,jy=Y@shift(Z,1)-Z@shift(Y,1),Z@shift(X,1)-X@shift(Z,1)
    distant=[i for i in range(n) if min(i,n-i)>=2*l]
    assert distant and np.max(abs(cov(x,x)[distant]))<1e-14
    for t in [0.7,2.1,5.3]:
        def evol(a):
            return U @ ((V @ a @ U)*np.exp(1j*Om*t)) @ V
        def integ(a):
            return U @ ((V @ a @ U)*(t*np.sinc(Om*t/(2*np.pi))*np.exp(.5j*Om*t))) @ V
        B=integ(jy)
        b=smooth(B)
        F=jordan(x,b)
        G=jordan(integ(smooth(jx)),evol(y))
        assert np.max(abs(dot(x[0],b)))<1e-12
        assert np.max(abs(np.trace(F,axis1=1,axis2=2)))<1e-11
        assert np.max(abs(cov(F,F)-cov(G,G)))<1e-12
        assert cov(G-F,G-F).sum()<=4*cov(F,F).sum()+1e-12
        v=cov(b,b)[0]
        ref=sum(wi*wj*cov(B,B)[(i-j)%n] for i,wi in enumerate(w) for j,wj in enumerate(w))
        assert abs(v-ref)<1e-12 and v<=cov(B,B)[0]+1e-13
        assert v<=np.abs(cov(B,B)).sum()/l+1e-13
    print(f'N={n} l={l}: 3 times, {len(distant)} disjoint shifts. Both product laws and smoothed transfer passed.')

for n in range(51,67):
    nu=Q(n,100)
    p,q=2-2*nu,2-3*nu
    assert 2*q<p and 2*nu-Q(3,2)<0
    assert 2-2*nu-nu==q and p+2-4*nu==2*q
    for k in range(101):
        theta=Q(k,100)
        assert (q<=(2*nu-1)*theta)==(nu>=(2+theta)/(3+2*theta))
        assert (2*q<=(2*nu-1)*theta)==(nu>=(2+theta/2)/(3+theta))
print('Exact exponent ledger passed for 1616 parameter pairs.')
for n in [8,9]:
    ring(n,2)
