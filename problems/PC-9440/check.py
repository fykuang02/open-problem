"""Time-two linked coefficient by exact band-limited angle quadrature."""
import numpy as np
from itertools import product
from scipy.special import eval_legendre
I=np.eye(2)
X=np.array([[0.,1],[1,0]])
Y=np.array([[0.,-1j],[1j,0]])
Z=np.diag([1.,-1.])
G=np.kron(X,X)+np.kron(Y,Y)
def rot(P,t):
    return np.cos(t)[...,None,None]*I+1j*np.sin(t)[...,None,None]*P
def angles(k):
    p=2*np.pi*np.arange(k)/k
    r=rot(X,p)[:,None]@rot(Z,p)[None,:]
    r=r.reshape(-1,2,2)
    return (r[:,None]@r[None,:]).reshape(-1,2,2)
tr=lambda A: A.trace(axis1=-2,axis2=-1)
V=angles(5)
w=tr(V@V)
m=np.mean(abs(w)**2)
h=np.array([tr(P@V@V) for P in (X,Y,Z)])
C=(h@h.conj().T/len(V)).real
D=np.array([[(w.conj()*tr(P@V@Q@V)).mean() for P in (X,Y,Z)] for Q in (X,Y,Z)])
np.testing.assert_allclose(C,-D,atol=1.e-12)
coeff=-4+2*sum(np.diag(C)[:2]**2)/m**2
print("t=2, m and c, curvature coefficient",*(f"{x:.8f}" for x in [m,*np.diag(C),coeff]))
# Independent single active bond at two periods. Polynomial gate expansion exact through order 2.
A=np.eye(4)
vals=np.zeros(3)
for i in range(0,len(V),5):
    P=np.einsum('aij,bkl->abikjl',V[i:i+5],V).reshape(-1,4,4)
    q=tr(P@P)
    h=2j*tr(G@P@P)
    f=-tr(G@G@P@P+G@P@G@P)
    vals+=[sum(abs(q)**2),2*(q.conj()@h).real,sum(abs(h)**2)+2*(q.conj()@f).real]
np.testing.assert_allclose(vals/len(V)**2,[m*m,0,m*m*coeff],atol=2.e-11)
V=angles(15)
for t in range(1,8):
    mt=2+eval_legendre(t,0)**4-eval_legendre(t-1,0)**4
    avg=np.mean(abs(tr(np.linalg.matrix_power(V,t)))**2)
    assert abs(mt-avg)<1.e-12
    print("t, per-site K",t,f"{mt:.8f}")
