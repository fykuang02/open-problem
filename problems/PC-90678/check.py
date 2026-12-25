"""Small duality and boundary identities. NumPy required."""
import numpy as np
s=4*np.pi
for N in (3,4,5):
    lam=np.sin(np.pi*np.arange(N)/N)
    F=np.fft.fft(np.eye(N))/np.sqrt(N)
    K=(F.conj().T@(lam[:,None]*F)).real
    G=(F[1:].conj().T@(F[1:]/lam[1:,None])).real
    W=K[1:,1:]
    d=np.subtract.outer(np.arange(N-1),np.arange(N-1))
    A=-2/(np.pi*(4*d*d-1))
    B=np.diag((A-W).sum(axis=1))
    excess=W+B-A
    assert np.linalg.eigvalsh(excess).min()>-1e-12
    assert np.max(abs(excess.sum(axis=1)))<1e-12
    assert np.min(np.diag(B))>0
    f=np.indices((11,)*(N-1)).reshape(N-1,-1).T-5
    x=np.column_stack((np.zeros(len(f)),f))
    x-=x.mean(axis=1,keepdims=True)
    def cov(t):
        w=np.exp(-t*(x*(x@K)).sum(axis=1)/2)
        return x.T@(x*w[:,None])/w.sum()
    for b in (.72*s,s,1.4*s):
        a=s*s/b
        err=np.max(abs(b*cov(b)+a*cov(a)-G))
        print("ring",N,"beta %.7f duality error %.2e"%(b,err))
        assert err<1e-10
