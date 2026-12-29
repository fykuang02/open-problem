import numpy as np
from scipy.linalg import expm
I=np.eye(2)
Z=np.diag([1.,-1.])
X=np.array([[0.,1.],[1.,0.]])
k=np.kron
eta=0.4
u=np.array([eta,0.,0.,np.sqrt(1-eta**2)])
P=np.outer(u,u)
def at(A,i):
    return k(k(np.eye(2**i),A),np.eye(2**(2-i)))
H=k(sum(at((I-Z)/2,i) for i in range(3)),np.eye(8))
v=k(np.ones(8)/np.sqrt(8),np.eye(8)[0])
T=2*np.pi
for A,order in [(Z,2),(X,4)]:
    W=k(at(A,0),k(P,I))+k(at(A,1),k(I,P))
    losses=[]
    for g in (0.02,0.01,0.005):
        y=expm(-1j*T*(H+g*W))@v
        losses.append(np.linalg.norm(y-v*(v@y))**2)
    slope=np.log2(losses[-2]/losses[-1])
    print('expected',order,'observed %.4f'%slope)
    assert abs(slope-order)<0.03
    if order==2:
        assert abs(losses[-1]/(T*g)**2-2*eta**2)<1e-3
