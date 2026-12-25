"""Finite model-space compression by the Takenaka-Malmquist basis."""
import numpy as np
from scipy.linalg import expm
def test(nodes,diag=False):
    n=len(nodes)
    z=np.exp(2j*np.pi*np.arange(2048)/2048)
    def basis(z):
        out=[]
        b=np.ones_like(z,dtype=complex)
        for w in nodes:
            den=1-np.conj(w)*z
            out.append(b*np.sqrt(1-abs(w)**2)/den)
            b=b*(z-w)/den
        return np.stack(out,axis=-1)
    F=basis(z)
    I=np.eye(n)
    assert np.linalg.norm(F.conj().T@F/len(z)-I)<1e-10
    S=F.conj().T@(z[:,None]*F)/len(z)
    if diag:
        assert max(min(abs(v-nodes)) for v in np.linalg.eigvals(S))<1e-7
    slow=basis(1.).conj()
    d=np.sum((1-abs(nodes)**2)/abs(1-nodes)**2)
    assert abs(np.vdot(slow,slow)-d)<1e-9
    slow/=np.sqrt(d)
    fast=basis(.7*4.**(-n)).conj()
    fast/=np.linalg.norm(fast)
    # Complex rays for the two defect ranges.
    E=[slow,fast]
    for op in [S,S.conj().T]:
        D=I-op@op.conj().T
        eig,Q=np.linalg.eigh(D)
        assert np.max(abs(eig[:-1]))<1e-10
        E.append(Q[:,-1])
    E=np.column_stack(E)
    def span(F):
        U,s,_=np.linalg.svd(F,full_matrices=False)
        return U[:,s>1e-9]
    B=span(E)
    for k in range(4):
        C=span(np.column_stack([B,S@B,S.conj().T@B]))
        assert C.shape[1]-B.shape[1]<=8
        assert np.linalg.norm((I-C@C.conj().T)@S@B)<1e-7
        B=C
    t=.5*d
    M=expm(t*(S-I))
    for p in [slow,fast]:
        corr=np.mean(np.exp(t*(z-1))*abs(F@p)**2)
        assert abs(np.vdot(p,M@p)-corr)<1e-10
    assert abs(np.vdot(fast,M@fast)-np.exp(-t))<8*4.**(-n)+1e-10
    print(n,"slow at d/2 %.6f, fast %.6f"%(abs(np.vdot(slow,M@slow)),abs(np.vdot(fast,M@fast))))
test(np.array([.03+.1j,.13,.2j,-.2,-.12j]),True)
for n in [12,24,48,96]:
    test(.21*np.exp(2j*np.pi*np.arange(n)/n))
print("Projection, defect, span-growth and time-integral tests passed.")
