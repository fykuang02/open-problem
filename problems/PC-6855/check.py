"""Verify the local lift without time integration."""
import numpy as np
from itertools import product
k=np.kron
eye=np.eye(2)
s=np.array([[0,1.],[0,0]])
x=s+s.T
y=1j*(s.T-s)
z=np.diag([1.,-1.])
H=.43*x-.2*y
l=s+.39*z+.12j*x
A=y+.3*z
def D(v,a):return v.T.conj()@a@v-(v.T.conj()@v@a+a@v.T.conj()@v)/2
def ad(v,a):return 1j*(v@a-a@v)
def K(a):return ad(k(H,eye),a)
def V(a):return ad(k(l,s.T)+k(l.T.conj(),s),a)
def R(a):return 4*D(k(eye,s),a)
def P(a):return k(a[::2,::2],eye)
def inv(a):
    assert np.linalg.norm(P(a))<1e-12
    w=-a.copy()/2
    w[1::2,1::2]/=2
    return w
w=k(A,eye)
u=-inv(V(w))
target=k(ad(H,A)+D(l,A),eye)
assert np.linalg.norm(P(V(u)+K(w))-target)<1e-12
v=-inv(V(u)+K(w)-target)
r=-inv(V(v)+K(u))
for e in [.2,.1,.05,.025]:
    Q=w+e*u+e**2*v+e**3*r
    residue=(R(Q)+e*V(Q)+e**2*K(Q))/e**2-target
    assert np.linalg.norm(residue-e**2*(V(r)+K(v)+e*K(r)))<1e-10
    print('epsilon %.3f scaled defect %.7f'%(e,np.linalg.norm(residue,2)/e**2))
# Nonuniformly relaxing Ising example.
X=k(x,eye);Y=k(y,eye);Z=k(eye,z)
H2=k(z,2*eye+z)/2
for n in [3,10,200]:
    Y0=Y@np.linalg.inv(2*np.eye(4)+Z)
    err=np.linalg.norm(ad(H2,Y0)-X,2)
    assert err<1e-12
    print('n',n,'commutator defect',round(err,12))
