"""Targeted algebra, tracial identities, and normalization checks for PC-14065.
Run from this directory with Python, sympy, numpy, scipy and mpmath.
No inference of a long-time exponent from a small chain is made.
"""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'
import sympy as sp
from math import sqrt
import numpy as np
from numpy.linalg import eigh, norm
from mpmath import mp
from scipy.special import gamma
v=sp.Symbol('v',real=True)
lam=(3-v)/(5-3*v)
a=v/lam+v-sp.Rational(3,2)
b=(4*v/3-1)/lam+sp.Rational(1,6)
assert sp.cancel(a-b)==0
assert sp.cancel(a+(8*v**2-19*v+9)/(2*(3-v)))==0
h=(19-sp.sqrt(73))/16
w=(3-4*h)/(3-h)
beta=(1+5*w)/(8+4*w)
for q in [a.subs(v,h),w*h+(1-w)*(4*h/3-1),w*(h-sp.Rational(3,2))+(1-w)/6,
          w*(1-2*beta)+(1-w)*(sp.Rational(1,6)-4*beta/3)]:
    assert sp.simplify(q)==0
assert float((2-2*h)*(2*h-1))>.21
assert float((2-2*h)*(2*h-1)/h)>.325
print('exponent',float(h),'beta',float(beta),'low-frequency exponent',float(2*h-1))
print('geometric crossing, both logarithmic powers and window margins passed')

# Spin chain with open ends. Test both packet widths in the endpoint telescoping formula.
def finite(n):
    d=2**n
    sig=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)/2
    S=np.array([[np.kron(np.kron(np.eye(2**i),q),np.eye(2**(n-i-1))) for q in sig] for i in range(n)])
    J=np.empty_like(S[:-1])
    for i in range(n-1):
        for p in range(3):
            q,r=(p+1)%3,(p+2)%3
            J[i,p]=S[i,q]@S[i+1,r]-S[i,r]@S[i+1,q]
    H=np.sum(S[:-1]@S[1:],axis=(0,1))
    E,O=eigh(H)
    om=E[:,None]-E[None,:]
    JJ=O.conj().T@J@O
    def cross(A,B):
        return (A[0]@B[1]+B[1]@A[0]-A[1]@B[0]-B[0]@A[1])/2
    def at(t):
        return O@(JJ*(t*np.sinc(om*t/(2*np.pi))*np.exp(.5j*t*om)))@O.conj().T
    def U(X,t):return O@((O.conj().T@X@O)*np.exp(1j*t*om))@O.conj().T
    def err(x):return norm(x.ravel())/sqrt(d)
    errors=[]
    for t in [0.125,0.8,1.9]:
        B=at(t)
        K=np.array([cross(U(b,t),b) for b in B])
        errors.append(err(at(2*t)-B-U(B,t)))
        errors.append(err(np.trace(K,axis1=-2,axis2=-1)/sqrt(d)))
        errors.append(err(S[1:-1]-U(S[1:-1],t)+B[:-1]-B[1:]))
        for u in [1,2]:
            a,b=0,n-u-1
            avgS=np.stack([np.mean(S[i:i+u],axis=0) for i in range(b+1)])
            avgB=np.stack([np.mean(B[i:i+u],axis=0) for i in range(b+1)])
            Q=sum((cross(avgS[i],avgS[j]) for j in range(a+1,b+1) for i in range(a+1,j)),np.zeros_like(H))
            rhs=sum(cross(avgB[a]-avgB[i-1],U(avgS[i],t))+cross(avgS[i],avgB[i]-avgB[b]) for i in range(a+1,b+1))
            errors.append(err(U(Q,t)-Q-rhs))
    for s in [.125,.375,1.0]:
        j=JJ[(n-1)//2,2]
        # Integral of 2(1-cos(lambda t))/lambda^2 with exponential damping.
        G=np.sum(abs(j)**2*(2/s)/(s*s+om**2))/d
        I=np.sum(abs(j)**2*s**2/(s*s+om**2))/d/s**(4/3)
        errors.append(abs(I-.5*s**(5/3)*G))
    assert max(errors)<1e-11
    print('open N',n,'checks',len(errors),'max residual',format(max(errors),'.3g'))
for n in (5,6): finite(n)

# Even signed profile to test the discrete Green function, including the origin.
for x in range(1,39):
    a=[max(x-abs(j),0) for j in range(-x-1,x+2)]
    assert sum(a)==x*x
    for i,j in enumerate(range(-x,x+1),1):
        assert 2*a[i]-a[i-1]-a[i+1]==2*(j==0)-(abs(j)==x)
print('38 triangular kernels passed')
mp.dps=38
q=mp.quad(lambda x:x**(mp.mpf(1)/3)/(1+x*x),[0,1,mp.inf])
assert abs(q-mp.pi/mp.sqrt(3))<mp.mpf('1e-22')
# Sine/cosine constant via the Laplace representation of z^{-5/3}.
q=mp.quad(lambda x:x**(-mp.mpf(1)/3)/(1+x*x),[0,1,mp.inf])/mp.gamma(mp.mpf(5)/3)
assert abs(q-mp.pi/(mp.sqrt(3)*mp.gamma(mp.mpf(5)/3)))<mp.mpf('1e-22')
assert 2*mp.sqrt(2)*(mp.exp(mp.mpf(1)/8)-1)<mp.mpf(1)/2
print('transform constants and word-weight perturbation passed')
for c in [.22264166,.23637813]:
    print('predicted cut coefficient',c,'implies two-sided spectral mass prefactor',format(c*3*sqrt(3)*gamma(5/3)/(8*np.pi),'.10f'))
