import numpy as np
from scipy.linalg import expm
from functools import reduce
X=np.array([[0,1],[1,0]],complex)
Z=np.diag([1.,-1.])
Y=1j*X@Z
I=np.eye(2)
def prod(*a):return reduce(np.kron,a)
def op(n,i,b):return prod(*(b if j==i else I for j in range(n)))
def bracket(a,b):return a@b-b@a
def test(U,P,n):
    sign=2*P-np.eye(2**(n-1))
    A=U.conj().T@op(n,n-1,X)@U
    assert np.allclose(A,prod(X,sign))
    assert np.allclose(.5j*bracket(A,op(n,0,Z)),prod(Y,sign))
    assert np.allclose(U.conj().T@op(n,n-1,Y)@U,prod(Y,sign))
    assert np.allclose(U.conj().T@op(n,n-1,Z)@U,op(n,0,Z))
n=5
H=sum(np.sqrt(j*(n-j))/(2*n)*sum(op(n,j-1,s)@op(n,j,s) for s in [X,Y]) for j in range(1,n))
P=(np.eye(16)+prod(Z,Z,Z,Z))/2
test(expm(-1j*n*np.pi*H/2),P,n)
for a in [0.6,-0.6]:
    state=(np.eye(16)+a*prod(Z,Z,Z,Z))/16
    print('parity bias %.2f lower bound and exact error %.6f'%(a,1-np.trace(P@state)))
r=2
y=np.eye(4).reshape(-1)/2
B=np.outer(y,y)
U=prod(I,B)+prod(Z,np.eye(16)-B)
shift=np.eye(32).reshape((2,)*5+(32,)).transpose(1,2,3,4,0,5).reshape((32,32))
test(shift@U,B,5)
for p in [y,np.eye(16)[0],np.eye(16)[2]]:
    print('two-pair error %.6f'%(1-p@B@p))
A=1j*X
D=expm(-.25j*np.pi*Z)
assert np.allclose(A@D@A.conj().T@D.conj().T,1j*Z)
print('adjoint identities and two-control recursion passed')
