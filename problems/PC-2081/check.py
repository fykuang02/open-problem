"""Check finite versions of the source shift and cavity identities."""
import numpy as np

rng=np.random.default_rng(2081)
n=27
sites=list(np.ndindex(3,3,3))
H=np.diag(.33*rng.normal(size=n))
for i,x in enumerate(sites):
    for j,y in enumerate(sites):
        if sum(a!=b for a,b in zip(x,y))==1:
            H[i,j]=1.
tests=rng.normal(size=(n,n))
cases=0
for k in (1,2,4,8):
    ids=rng.permutation(n)
    K=H[np.ix_(ids,ids)]
    A=K[:k,:k]-np.eye(k)*np.trace(K[:k,:k])/k
    B=K[k:,:k]
    C=K[k:,k:]
    for eta in (.37,.026,.002):
        z=.7+1j*eta
        G=np.linalg.inv(C-z*np.eye(n-k))
        M=B.T@G@B
        D=z*np.eye(k)-A+M
        for a in (0,.1,1.,10.):
            T=np.linalg.inv(C-z*np.eye(n-k)-1j*a*B@B.T)
            lhs=np.linalg.solve(np.eye(k)-1j*a*M,M)
            assert np.allclose(lhs,B.T@T@B,rtol=1e-9,atol=1e-10)
            U=np.eye(k)-1j*a*M
            lower=U.conj().T@U-np.eye(k)-a*a*M.conj().T@M
            assert np.linalg.eigvalsh(lower).min()>-2e-9
            assert np.trace(lhs).imag>=0
        ratios=[]
        for s in np.linspace(-1.25,1.25,9):
            direct=np.block([[A+s*np.eye(k),B.T],[B,C]])-z*np.eye(n)
            R=np.linalg.inv(direct)
            shift=s*np.eye(k)-D
            Y=np.vstack((np.eye(k),-G@B))@np.linalg.inv(shift)
            assert np.allclose(Y,R[:,:k],rtol=1e-8,atol=1e-10)
            adj=np.linalg.det(shift)*np.linalg.inv(shift)
            poly=np.vstack((np.eye(k),-G@B))@adj
            x=(tests[:,:k]*abs(R[:,:k])**2).sum()
            y=(tests[:,:k]*abs(poly)**2).sum()
            assert np.isclose(y,x*abs(np.linalg.det(shift))**2,rtol=1e-8,atol=1e-9)
            if k==1:
                ratios.append(x/R[0,0].imag)
            cases+=1
        if k==1:
            assert np.allclose(ratios,ratios[0])
print("source-shift and adjugate checks",cases)
print("cavity derivative and matrix inequalities",4*3*4)
print("single-source normalized test invariant at three heights")
