"""A densely diagonalized periodic Ising chain. Check also an adjacent split."""
import numpy as np
from functools import reduce
I=np.eye(2);X=np.array([[0.,1],[1.,0]]);Z=np.diag([1.,-1])
N=5
def A(a,k):
    return reduce(np.kron,[a if i==k%N else I for i in range(N)])
H=sum(A(X,i)@A(X,i+1)+.809*A(Z,i)+.701*A(X,i) for i in range(N))
E,S=np.linalg.eigh(H)
beta=.7
rho=np.exp(-beta*E);rho=rho/rho.sum()
D=E[:,None]-E[None,:]
V=S.T@A(Z,2)@S; W=S.T@A(X,0)@S
tau=lambda a:sum(rho*a.diagonal())
def test(t,q):
    a,b,c,d=q;p=b+c;h=c+d
    shift=b-(p-h)/2
    T=lambda t:W*np.exp(1j*t*D)
    F=lambda t:np.trace((rho[:,None]**a*T(t))@(rho[:,None]**b*V)@(rho[:,None]**c*T(t))@(rho[:,None]**d*V))
    L=T(t)*np.exp(p*beta*D/2)
    R=V*np.exp(h*beta*D/2)
    B=L@R; C=R@L
    assert abs(tau(B@C.T.conj())-F(t+1j*beta*shift))<1e-11
    assert abs(tau((B-C)@(B-C).T.conj())-tau(B@B.T.conj())-tau(C@C.T.conj())+2*F(t+1j*beta*shift).real)<1e-11
    assert abs(tau(L@L.T.conj())-np.trace((rho[:,None]**(1-p)*W)@(rho[:,None]**p*W)))<1e-11
for t in (.01,.31,1.0,2.73,8.4):
    for q in [(.5,.5,0,0),(.12,.35,.29,.24),(0,0,0,1),(.25,)*4]:
        test(t,q)
print("20 complex shift, square and thermal baseline checks passed")
