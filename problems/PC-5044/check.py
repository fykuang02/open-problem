"""Dense two-site tests, plus linear propagation on the flag registers."""
import numpy as np

def gate(theta):
    U=np.zeros((81,81))
    for l in range(9):
        a,i=divmod(l,3)
        for r in range(9):
            b,j=divmod(r,3)
            L=3*((a+b)%3)+(i+j)%3
            R=3*((a+2*b)%3)+(i+2*j)%3
            U[L*9+R,l*9+r]=1
    U[:,[0,9]]=U[:,[0,9]]@np.array([[np.cos(theta),-np.sin(theta)],[np.sin(theta),np.cos(theta)]])
    return U

def defect(A):
    return np.linalg.matrix_rank(A.T@A-np.eye(len(A)),tol=1e-10)
for t in [0.,.1,.01,.001]:
    U=gate(t)
    assert defect(U)==0
    R=U.reshape(9,9,9,9).transpose(0,2,1,3).reshape(81,81)
    S=U.reshape(9,9,9,9).transpose(0,3,2,1).reshape(81,81)
    assert defect(R)==(4 if t else 0)
    if not t:assert not defect(S)
    print('theta %.3f  norm distance %.8f  realignment defect rank %d'%(t,np.linalg.norm(U-gate(0),ord=2),defect(R)))
    for j in range(2):
        v=np.array([2,-1,-1])
        a=np.repeat(v,3)
        diag=np.repeat(a,9) if j==0 else np.tile(a,9)
        B=U.T@(diag[:,None]*U)
        assert np.linalg.norm(B-np.diag(np.diag(B)))<1e-10
        assert np.linalg.norm(B.diagonal().reshape(9,9).sum(axis=0))<1e-10
        assert np.linalg.norm(B.diagonal().reshape(9,9).sum(axis=1))<1e-10

n=410
for parity in range(2):
    x=np.zeros(n,int)
    x[204+parity]=1
    for j in range(1,201):
        p=j%2
        a=x[p:-1:2].copy()
        b=x[p+1:n-p:2].copy()
        x[p:-1:2]=(a+b)%3
        x[p+1:n-p:2]=(a+2*b)%3
        pos=np.flatnonzero(x)
        assert pos[-1]-pos[0]+1==2*j
print('both parities checked through 200 layers')
for k in range(1,7):
    value=sum((x*y)**k for x in [2,-1,-1] for y in [2,-1,-1])//9
    assert 9*value==(2**k+2*(-1)**k)**2
    print('moment',k,value)
