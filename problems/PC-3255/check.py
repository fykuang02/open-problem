"""Finite inverse and inertia tests for a synthetic coupled chain."""
import numpy as np
# Exact scalar relaxation test. In tangent coordinates z and transverse y,
# V = z^2 + t z^3/6 + c z^4/24 + d y^2/2 + w z^2 y/2.
from fractions import Fraction as Qf
d0,t0,c0,w0=map(Qf,(5,7,11,3))
def relaxed(z):
    y=-w0*z*z/(2*d0)
    return z*z+t0*z**3/6+c0*z**4/24+d0*y*y/2+w0*z*z*y/2
for z0 in [Qf(1,20),Qf(1,3),Qf(1)]:
    assert 3*(relaxed(z0)-relaxed(-z0))/z0**3==t0
    assert 12*(relaxed(z0)+relaxed(-z0)-2*z0**2)/z0**4==c0-3*w0*w0/d0
print("constrained cubic and quartic derivatives",t0,c0-3*w0*w0/d0)
rng=np.random.default_rng(3255)
N=8
A=2.4
h=.75
r=np.linspace(.25,.47,N)
J=np.zeros((N,N))
for i in range(N):
    j=(i+1)%N
    J[i,j]=J[j,i]=.03*(-1)**i
k=(h-J@r)/r-A*r*r/6
K=J+np.diag(k+A*r*r/2)
O=np.linalg.qr(rng.normal(size=(N,N)))[0]
Kn=O@K@O.T
T=np.einsum('ai,bi,ci,i->abc',O,O,O,A*r)
U=A*np.einsum('ai,bi,ci,di->abcd',O,O,O,O)
v=rng.normal(size=N)
l,Q=np.linalg.eigh(np.einsum('abcd,a,b->cd',U,v,v))
assert np.min(np.diff(l))>1e-8
def infer(X):
    K0=Q.T@X@Q
    s=np.einsum('abc,ai,bi,ci->i',T,Q,Q,Q)/A
    b=K0@s-A*s**3/3.
    k0=np.diag(K0)-A*s*s/2.
    J2=np.linalg.norm(K0-np.diag(np.diag(K0)))**2/(N-1)
    return np.sort(k0),J2,abs(b)
k0,J2,b=infer(Kn)
assert np.allclose(k0,np.sort(k)) and np.allclose(b,h)
assert abs(J2-np.linalg.norm(J)**2/(N-1))<1e-11
print("recovered minimum kappa, J and h",*[round(x,8) for x in (k0[0],J2**.5,b[0])])
b1=infer(Kn+.1*np.outer(O[:,0],O[:,0]))[2]
assert np.ptp(b1)>.02
print("rejected field spread",round(np.ptp(b1),8))
d=np.geomspace(.012,16,19)
C=.02*rng.normal(size=(N,len(d)))*d
M=np.eye(N)+(C/d)@(C/d).T
l,V=np.linalg.eigh(M)
P=(V*np.sqrt(l))@V.T
E=np.linalg.solve(P,C/d)
B=P@Kn@P+(C/d)@C.T
H=np.block([[B,C],[C.T,np.diag(d)]])
ev=np.linalg.eigvalsh(H)
assert ev.min()>0
ek=np.linalg.eigvalsh(Kn)
count=0
for t in np.geomspace(.005,5,400):
    eps=.004
    sig=.06
    high=6*t
    z=(ev<t).sum()-(d<t).sum()
    mat=Kn-t*np.eye(N)-t*t*(E/(d-t))@E.T
    assert (np.linalg.eigvalsh(mat)<0).sum()==z
    close=abs(d-t)<=eps*t
    mask=(~close)&(d<high)
    loss=close.sum()+((t*(E*E).sum(axis=0)/abs(d-t))[mask]).sum()/sig
    a=sig+t/(high-t)
    assert (ek<t*(1-a)).sum()-loss<=z<=(ek<t*(1+a)).sum()+loss
    count+=loss<1.
print("inertia and interval tests",400,"rank allowance below one",count)
