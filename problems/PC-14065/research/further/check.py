"""Checks of the estimates' algebra, two-box identities and Jacobi normalization.
Finite matrix tests do not prove infinite-time estimates.
"""
import os
for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from math import sqrt
from fractions import Fraction as F
import numpy as np
import sympy as sp
from scipy.special import airy,gamma
from scipy.linalg import solve_banded
from symmetry.check import crossz
def algebra():
    v=sp.Symbol('v')
    lam=6-8*v
    d=(lam-v)/(v-sp.S.Half)
    cubic=10*v**3-29*v**2+33*v-12
    assert sp.cancel(v-lam/2+(v-1)*d/v-cubic/(v*(2*v-1)))==0
    assert sp.discriminant(sp.diff(cubic,v),v)<0
    node=sp.RootOf(cubic,0)
    assert .6571131117788<float(node)<.6571131117790
    u=float(d.subs(v,node))
    assert .54726<u<.54727
    assert (2-2*float(node))*u*(float(node)-.5)>.05
    assert (1-float(node))*5/(16*float(node))<.5
    print('cubic root',node.evalf(16),'lambda',lam.subs(v,node).evalf(13),'delta',u)
    for vv in map(F,['0.657','0.6571','0.65711','0.657113','0.65711311']):
        x=6-8*vv
        a=vv*(vv-x/2)/(1-vv)
        b=(x-vv)/(vv-F(1,2))
        assert 0<a<b<vv
        dd=(a+b)/2
        eps=(b-a)/100
        l=x-eps
        assert vv-l+(vv-F(1,2))*dd<0
        assert vv-l/2-(1-vv)/vv*(dd-((l-x)/4+3*eps))<0
    assert F(1,32)+(F(4,25)-F(1,16))/16<F(1,25)
    assert 2*(F(7,15)*F(1,4)+F(8,15)*F(2,5))==F(33,50)
    assert F(1,4)-F(3,4)*F(17,50)==-F(1,200)
    assert F(1,4)-F(3,8)+F(1,10)==-F(1,40)
    assert F(1,32)+F(1,4)+3*F(7,96)==F(1,2)
    assert 2*F(3,8)*F(8,15)==F(2,5)
    assert F(1,4)-F(4,5)*F(1,2)<0
    print('five rational approaches to the threshold and single-cut exponents passed')

def physical(n,u,L):
    d=2**n
    op=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])/2
    S=np.array([[np.kron(np.kron(np.eye(2**i),p),np.eye(2**(n-i-1))) for p in op] for i in range(n)])
    J=np.roll(S,-1,axis=1)@np.roll(np.roll(S,1,axis=1),-1,axis=0)-np.roll(S,1,axis=1)@np.roll(np.roll(S,-1,axis=1),-1,axis=0)
    eig,V=np.linalg.eigh(np.sum(S@np.roll(S,-1,axis=0),axis=(0,1)))
    om=eig[:,None]-eig[None,:]
    def U(X,t):return V@((V.conj().T@X@V)*np.exp(1j*t*om))@V.conj().T
    def B(X,t):return V@((V.conj().T@X@V)*(t*np.sinc(om*t/(2*np.pi))*np.exp(.5j*t*om)))@V.conj().T
    errs=[]
    for s in [.125,.8,1.6]:
        T=B(J,s)
        for i in range(L):
            b=T[i]
            C=sum(T[(i+1+j+k)%n] for j in range(u) for k in range(u))/(u*u)
            M=sum(sum(S[(i+l)%n] for l in range(1,j+k+2)) for j in range(u) for k in range(u))/(u*u)
            D=b-C
            A=lambda t:crossz(U(M,t),M)
            errs.append(np.linalg.norm(D-U(M,s)+M)/sqrt(d))
            errs.append(np.linalg.norm(crossz(U(D,s),D)-A(s)-U(A(s),s)+A(2*s))/sqrt(d))
        def Y(j):return sum(T[(j+1+k)%n] for k in range(u))/u
        lhs=sum(crossz(U(sum(Y(i+a) for a in range(u))/u,s),T[i]) for i in range(L))
        rhs=sum(crossz(U(Y(j),s),sum(T[j-a] for a in range(u) if 0<=j-a<L)/u) for j in range(L+u-1))
        errs.append(np.linalg.norm(lhs-rhs)/sqrt(d))
        Q=sum(crossz(S[i],S[k]) for i in range(n) for k in range(i+1,n))
        P=lambda t:B(J[1,2],t)
        for m in [2,5,8]:
            x=np.vdot(P(m*s)-m*P(s),Q)
            y=sum(np.vdot(P((m-q)*s),U(Q,-s)-Q) for q in range(1,m))
            errs.append(abs(x-y)/d)
    print('N,u,L',n,u,L,'tests',len(errs),'max residual',max(errs))
    assert max(errs)<2e-11

def string():
    # Finite Jacobi matrix with its last output layer retained in ||Lv||.
    rng=np.random.default_rng(301)
    peak=0
    for n in range(2,13):
        b=rng.uniform(.8,1.5,2*n-1)
        A=np.diag(b,1)+np.diag(b,-1)
        e=np.eye(2*n)[0]
        d=np.r_[1,np.cumprod(b[:-1:2]/b[1::2])]
        for s in [.1,.3,1.]:
            inv=np.linalg.solve(A@A+s*s*np.eye(2*n),e)[0]
            c=(b[::2]*d)**2
            C=np.diag(c+np.r_[0,c[:-1]]+s*s*d*d)-np.diag(c[:-1],1)-np.diag(c[:-1],-1)
            peak=max(peak,abs(inv-np.linalg.inv(C)[0,0]))
    assert peak<1e-10
    print('33 Jacobi resolvent tests, max residual',peak)
    exact=-airy(0)[1]/airy(0)[0]
    assert abs(exact-3**(1/3)*gamma(2/3)/gamma(1/3))<1e-14
    # Synthetic continuum density y, not XXX data.
    for n in (100,500,2500):
        h=10/n
        p=np.arange(1,n)*h
        d=np.full((3,len(p)),-1/h);d[1]=2/h+h*p
        f=solve_banded((1,1),d,np.eye(1,len(p))[0]/h)
        print('linear mass density test',n,'energy',(1-f[0])/h,'target',exact)
    assert abs((1-f[0])/h-exact)<1e-5
if __name__=='__main__':
    algebra()
    for n,u,L in [(4,2,2),(5,2,4),(6,3,4)]:physical(n,u,L)
    string()
