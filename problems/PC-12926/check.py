import numpy as np
from scipy.linalg import eigh,expm
from scipy.integrate import solve_ivp

I=np.eye(2)
X=np.array([[0.,1],[1,0]])
Z=np.diag([1.,-1.])
def k(*a):
    r=a[0]
    for t in a[1:]:
        r=np.kron(r,t)
    return r
H=k(I,Z,I)
V=k(X,X,I)+0.6*k(I,X,Z)+0.5*k(Z,I,I)+k(I,I,X)
tau=0.3
def rhs(s,y):
    e,u=eigh(H+s*V)
    z=tau*(e[:,None]-e)/2
    f=np.divide(np.tanh(z),z,out=np.ones_like(z),where=abs(z)>1e-10)
    return (-tau/2*u@(f*(u.T@V@u))@u.T@y.reshape(8,8)).ravel()
O=solve_ivp(rhs,(0,1),np.eye(8).ravel(),rtol=1e-12,atol=1e-13).y[:,-1].reshape(8,8)
Y=k(O,O)
I8=np.eye(8)
def proj(j):
    A=[I,I,I]
    A[j]=X
    a=k(*A)
    A[j]=Z
    b=k(*A)
    e=np.eye(64)
    P=e-(e+k(a,a))@(e+k(b,b))/4
    return Y@P@np.linalg.inv(Y)
A,B=proj(0),proj(2)
L=A.T@A+B.T@B
w=np.linalg.eigvalsh(L)
err=np.linalg.norm(L@expm(-tau*(H+V)).ravel())
c=np.linalg.norm(A@B.T-B.T@A,2)
assert err<1e-10 and sum(w<1e-10)==4 and w[4]>=1-c-1e-10
assert np.linalg.norm(A@B-B@A)<1e-10
print('kernel dimension 4, TFD residual below 1e-10')
print('gap %.7f, lower bound %.7f'%(w[4],1-c))
