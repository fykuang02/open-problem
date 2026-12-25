"""Verify the block recursion, radial response and second difference numerically."""
import numpy as np
from scipy.linalg import block_diag
rng=np.random.default_rng(627)
for W in (2,4,8,16):
    n=6; z=.43
    A=[];B=[];D=[]
    for k in range(n):
        x=rng.normal(size=(W,W))
        a=(x+x.T)/np.sqrt(4*W)
        A.append(a)
        if k: B.append(np.tril(rng.normal(size=(W,W)))/np.sqrt(2*W))
        D.append(a-z*np.eye(W)-(0 if not k else B[-1].T@np.linalg.solve(D[-1],B[-1])))
    def product(b):
        x=np.linalg.inv(D[0])
        for i in range(n-1): x=-x@b[i]@np.linalg.inv(D[i+1])
        return x
    def full(a,b):
        x=block_diag(*a)
        for k,m in enumerate(b):
            u,v=slice(k*W,(k+1)*W),slice((k+1)*W,(k+2)*W)
            x[u,v]=m; x[v,u]=m.T
        return np.linalg.inv(x-z*np.eye(n*W))[:W,-W:]
    y=product(B)
    assert np.allclose(full(A,B),y)
    i=2; R=B[i].T@np.linalg.solve(D[i],B[i])
    t=.3*W**(-1.5); a0=A[i+1]; b0=B[i]
    def cost(u):
        return np.linalg.norm((1+u)*b0)**2+.5*np.linalg.norm(a0+u*(2+u)*R)**2
    diff=cost(t)+cost(-t)-2*cost(0.)
    expected=2*t*t*(np.linalg.norm(b0)**2+np.sum(a0*R)+(2+.5*t*t)*np.linalg.norm(R)**2)
    assert np.isclose(diff,expected)
    A[i+1]=a0+t*(2+t)*R; B[i]=(1+t)*b0
    err=np.max(abs(full(A,B)-(1+t)*y))/np.max(abs(y))
    print("W",W,"radial error %.3e, cost error %.3e"%(err,diff-expected))
    assert err<1.e-9
print("PASS. No sampling of microscopic eigenvalue statistics.")
