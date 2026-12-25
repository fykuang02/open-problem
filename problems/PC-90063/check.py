"""Exact matrix identities except for indicated floating point tolerance tests."""
import numpy as np
from scipy.linalg import expm, eigvalsh
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
N=6
I=np.eye(1<<N)
def op(P,i):
    return np.kron(np.kron(np.eye(1<<i),P),np.eye(1<<(N-1-i)))
x,y,z=([op(P,j) for j in range(N)] for P in [X,Y,Z])
H=-sum(z[j]@z[(j+1)%N]+2*x[j]+z[j]/2 for j in range(N))
def comm(a,b):
    return a@b-b@a
def d(a):
    return comm(H,a)
def tr(r,A):
    return np.trace(r@A)
def test(F,beta):
    L=z[0]-1j*F
    C=(z[0]@F+F@z[0])/2
    J=1j*comm(C,H)+L.conj().T@d(L)
    J=(J+J.conj().T)/2
    r=expm(-beta*H)
    r/=np.trace(r)
    q=L.conj().T@L
    dr=-1j*comm(C,r)+L@r@L.conj().T-(q@r+r@q)/2
    assert abs(tr(H,dr)-tr(r,J))<1e-10
    cost=tr(r,J).real+4/(np.e*beta)
    assert cost>=0
    for j in range(2,N-1):
        left=8*abs(tr(r,y[0]@y[j]))
        rhs=max(abs(eigvalsh(comm(F,d(y[j])))))+2*np.sqrt((9+1/(np.e*beta))*cost)
        assert left<=rhs+1e-9
    return tr(r,J).real
assert np.linalg.norm(d(z[0])-4j*y[0])<1.e-11
for beta in (.015,.4,2.,12.):
    vals=[test(F,beta) for F in (y[0]@x[3],(x[1]@z[3]-y[0]@y[5])/2)]
    print("beta",beta,"energy drifts"," ".join("%.8f"%a for a in vals))
print("Adjoint-generator identity and 24 cold-form inequalities passed.")
