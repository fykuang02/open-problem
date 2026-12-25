import numpy as np
from itertools import product
from functools import reduce
I,X,Y,Z=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])])
def rot(x,a):return np.cos(a/2)*I-1j*np.sin(a/2)*x
V=rot(X,1.3)
A=rot(X,np.pi-.2)
def tensor(s):return reduce(np.kron,s)
def test(t):
    w=3
    labels=sorted(product(range(4),repeat=w),key=lambda l:sum(bool(i) for i in l))
    basis=np.array([tensor([[I,X,Y,Z][i] for i in l]) for l in labels])
    U=np.eye(2**(w+1))
    for j in range(w):
        pos=[Z if i==j else I for i in range(w)]
        final=[V if i==j else I for i in range(w)]
        U=tensor(final+[A])@np.diag(np.exp(1j*t*np.diag(tensor(pos+[Z]))))@U
    Q=U@np.kron(basis,I)@U.conj().T
    outputs=np.trace(Q.reshape(-1,8,2,8,2),axis1=2,axis2=4)/2
    M=np.einsum("bij,aji->ab",outputs,basis)/8
    assert np.linalg.norm(M[10:,:10])<1.e-12
    def cost(m):return (1-max(abs(np.linalg.eigvals(m))))/t**2
    one=cost(M[1:10,1:10])
    other=cost(M[10:,10:])
    print("%.4f %.6f %.6f"%(t,one,other))
    assert abs(one-1)<.002 and other<(8/3)*(1-np.cos(.4))+.001
print("angle single_cost quotient_cost")
for t in [.04,.02,.01,.005]:test(t)
