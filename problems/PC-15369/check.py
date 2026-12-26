"""Checks in a Pauli basis, including finite-time feedback."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np
from scipy.linalg import expm

rng = np.random.default_rng(15369)
def herm(n):
    G = rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return (G+G.conj().T)/np.sqrt(2*n)

I,X,Y,Z = np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])
basis = [I,X,Y,Z]
pairs = np.array([np.kron(a,b) for a in basis for b in basis])
def local():
    return np.kron(expm(1j*herm(2)),expm(1j*herm(2)))
V = local()@expm(1j*(np.pi/4*(pairs[5]+pairs[10])+.19*pairs[15]))@local()
W = herm(4)

def run(eps,n):
    U = V@expm(1j*eps*W)
    H = U.reshape((2,)*4).transpose(0,2,1,3).reshape(4,4)
    z = np.linalg.norm(H@H.conj().T-np.eye(4))**2/12
    a = np.einsum('iab,jba->ij',pairs,U@pairs@U.conj().T)/4
    assert np.max(np.abs(a.imag))<1e-12
    a = a.real.reshape((4,)*4)
    assert abs(np.linalg.norm(a[1:,0,1:,0])**2-3*z)<1e-12
    assert abs(np.linalg.norm(a[0,1:,0,1:])**2-3*z)<1e-12
    K = np.eye(4)[:,0].reshape(4,1,1)
    for _ in range(n):
        K = np.einsum('aijb,bxy->aixjy',a,K).reshape(4,4*K.shape[1],-1)
    d = 4**n
    F = [np.diag((np.arange(d)%(4**(n-j))==0).astype(float)) for j in range(n+1)]
    R = [F[0]]+[F[i]-F[i-1] for i in range(1,n+1)]
    obs = np.stack([np.diag(r) for r in R])
    states = obs.T/obs.sum(1)
    A = obs@(K**2).sum(0)@states
    assert np.max(np.abs(A.sum(0)-1))<1e-12
    assert np.max(np.abs(np.diag(A)[1:]-(1-z)))<1e-12
    fwd = back = 0.
    for j,f in enumerate(F):
        err = np.linalg.eigvalsh((K@f@K.transpose(0,2,1)).sum(0)-f)
        dev = (K.transpose(0,2,1)@f@K).sum(0)-f
        fwd = max(fwd,np.abs(err).sum()/np.trace(f))
        back = max(back,np.abs(np.linalg.eigvalsh(dev)).max())
        assert np.abs(err).sum()/np.trace(f) <= 9*j*z+1e-12
        assert np.abs(np.linalg.eigvalsh(dev)).max() <= 3*(n-j)*z+1e-12
    tails = np.cumsum(A[:,n])[::-1]
    for s in range(1,n+1):
        assert z*(.25-3*z)**(s-1)-2e-12 <= tails[s] <= z*(.25+3*z)**(s-1)+2e-12
        for j in range(s,n+1):
            assert abs(A[:j-s+1,j].sum()-tails[s])<1e-12
    if n==3:
        print("eps=%.4f z=%.7g fwd=%.7g back=%.7g"%(eps,z,fwd,back))
        if z>1e-9:
            print("  P(J>=s)/z for s=1,2,3:",np.round(tails[1:]/z,7))
        return
    # Unprojected X input and Z probe.
    m = round(1/z)
    initial = np.eye(d)[1]
    probe = np.repeat([1,-1,-1,1],d//4)
    S = sum(np.kron(k,k) for k in K)
    x = np.outer(initial,initial).reshape(-1)
    for _ in range(m):
        x = S@x
    exact = probe@np.diag(x.reshape(d,d))
    compressed = probe@states@np.linalg.matrix_power(A,m)[:,-1]
    p0,p1 = A[n,n],A[n-1,n]
    prediction = 1-p0**m-(4/3)*m*p1*p0**(m-1)
    assert abs(compressed-prediction)<1e-10
    print(f"n={n} m={m} exact={exact:.8f} compressed={compressed:.8f} diff={abs(exact-compressed):.4g}")

for eps in (0.,.08,.04,.02,.01):
    run(eps,3)
for eps in (.08,.04,.02):
    run(eps,2)
