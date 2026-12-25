"""Direct and inverse error test for individually commuting decompositions."""
import numpy as np
from scipy.linalg import expm,norm
I=np.eye(2)
X=np.array([[0,1],[1,0.]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
def t(a,b,c):
 return np.kron(np.kron(a,b),c)
def size(M):
 return norm(M,2)
# Distinct frames on the middle site in the two reference factors.
P=.13*t(Z,Z,I)
Q=-.17*t(I,Z,Z)
A=np.eye(8)
for eps in (.04,.01,.0025,.000625):
 D=eps*eps*t(Z,I,Z)
 G=P+Q+D
 U=expm(1j*eps*t(I,X,I))
 V=expm(-1j*eps*t(I,Y,I))
 p=U@P@U.conj().T
 q=V@Q@V.conj().T
 assert size(p@q-q@p)>1e-9
 sig=expm(2*q)@expm(2*p)
 direct=expm(-G)@sig@expm(-G)
 inverse=expm(G)@np.linalg.inv(sig)@expm(G)
 err=size(direct-A)
 inv=size(inverse-A)
 bound=np.expm1(2*size(D)+2*np.exp(4*.30)*(size(p-P)+size(q-Q)))
 assert err<=bound<1 and inv<=bound/(1-bound)
 assert size(direct@inverse-A)<1e-11
 print('epsilon %.7f direct %.8f inverse %.8f upper %.8f'%(eps,err,inv,bound))
