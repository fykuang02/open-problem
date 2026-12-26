"""Tests of covariance recursion, pulse comparison and overlap bounds."""
from math import sqrt, factorial
import numpy as np


def F(q):
    return q*q*(1.5+2*q)


def dF(q):
    return q*(3+6*q)


def evaluate(T,h,n):
    # One projected Euler step of the causal effective process. Its Gram
    # update is computed independently of the response representation.
    R=np.eye(n+1)
    C=np.eye(n+1)
    H=np.zeros_like(R)
    for i in range(n):
        sl=slice(0,i+1)
        D=C[sl,sl]
        u=h*h*dF(C[i,sl])*R[i,sl]
        u[-1]=1.
        cov=F(C[i,sl])@H[sl,sl].T
        seed=F(C[i,0])/T
        x=D@u
        # The new vector before normalization has coefficients u in old
        # states, plus h times the sum of the seed and the new Gaussian.
        z=sqrt(x@u+2*h*(cov+seed*C[sl,0])@u+h*h*(F(1)+seed**2))
        C[i+1,sl]=C[sl,i+1]=(x+h*(cov+seed*C[sl,0]))/z
        R[i+1,sl]=u@R[sl,sl]/z
        H[i+1,sl]=u@H[sl,sl]
        H[i+1,i]+=h
        H[i+1,sl]/=z
    c,r=C[:,0],R[:,0]
    err=max(abs(C-np.outer(c,c)-H@F(C)@H.T).max(),abs(c-r-H@F(c)/T).max())
    assert err<2e-11 and R.min()>=0 and C.min()>=0
    assert np.max(H*r[None,:]-h*r[:,None])<1e-12
    # Split each response at an intermediate pulse.
    for j in range(n):
        assert np.max(np.outer(R[j:,j],R[j,:j+1])-R[j:,:j+1])<1e-12
    # Finite depth test and bound by row sums of powers of H.
    z=1.
    g=c.copy()
    bound=np.zeros_like(c)
    for depth in range(12):
        z=F(z)/(T*T+F(z))
        g=H@F(g)/T
        bound=r+dF(1)/T*(H@bound)
        assert np.max(g*g-z)<1e-12 and np.max(c-g-bound)<1e-11
        if depth==0:
            assert np.max(abs(c-g-r))<1e-12
    # Direct finite-cut comparison for every split. c_s need not be constant.
    for cut in range(n):
        m=C[cut:,cut:].min()
        tail=H[cut:,cut:].sum(axis=1)
        early=r[cut:]+H[cut:,:cut]@F(c[:cut])/T
        assert np.min(C[cut:,cut:]-np.outer(c[cut:],c[cut:])-F(m)*np.outer(tail,tail))>-1.e-10
        assert np.max(c[cut:]-early-F(c[cut:].max())*tail/T)<1.e-10
    return c[-1],r[-1]


qc=(1+sqrt(37))/12
Td=sqrt(F(qc)*(1-qc)/qc)
assert abs(Td-.805166)<1.e-6
print("critical optimizer %.9f  MCT %.9f"%(qc,Td))
for ratio in (1.,1.001,1.01,1.0377,1.1,1.5):
    T=ratio*Td
    z=1.
    for i in range(1,5001):
        z=F(z)/(T*T+F(z))
        if z<1.e-12:
            break
    if ratio==1:
        assert z>=qc-1.e-10
    else:
        assert z<1.e-12
    print("T/Td %.4f early fraction >= %.7f depth for z<1e-12 %s"%
          (ratio,1.-1./ratio,str(i) if i<5000 else "no crossing"))
for ratio in (1.01,1.1,2.):
    a=np.array(evaluate(Td*ratio,.025,160))
    b=np.array(evaluate(Td*ratio,.0125,320))
    assert max(abs(a-b))<.04
    print("T/Td %.2f, t=4, fine c %.6f r %.6f step difference %.6f"%
          (ratio,b[0],b[1],max(abs(a-b))))
# Coefficient identity and the sharp algebraic bound including mixed powers.
g=np.arange(1.,101.)/100
for z in g:
    for q in g*sqrt(z):
        m=q*q/z
        assert F(q)**2<=F(m)*F(z)+1.e-12
        assert (m-q*q)*(F(q)/q)**2 <= Td*Td*F(m)+1.e-12
print("Gram, pulse, split, depth and 10000 interpolation tests passed")
A=qc/(Td*Td+F(qc))
B=6*qc-.5
limit=np.pi/(A*sqrt(B))
error=np.inf
for tau in (1.e-3,1.e-5,1.e-7):
    z,steps=1.,0
    while z>=.1:
        z=F(z)/(F(z)+tau+Td*Td)
        steps+=1
    scaled=steps*sqrt(tau)
    assert abs(limit-scaled)<error
    error=abs(limit-scaled)
    print("tau %.1e depth %d scaled %.7f limiting %.7f"%(tau,steps,scaled,limit))
assert error<.001
