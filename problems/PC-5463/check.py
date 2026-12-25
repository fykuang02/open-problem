"""Loop checks of the sector map for internal symmetry and moving momentum."""
import numpy as np
def wind(seq):
    z=np.asarray(seq)
    return int(np.rint(np.angle(z[1:]/z[:-1]).sum()/(2*np.pi)))
for p in (3,4,7):
    zeta=np.exp(2j*np.pi/p)
    U=np.diag(zeta**np.arange(p))
    S=np.roll(np.eye(p),1,axis=0)
    w=list(range(1,p))+[-p*(p-1)//2]
    x=np.r_[0,np.cumsum(w[:-1])]
    loops=[]
    moving=[]
    induced=[]
    for k in np.linspace(0,2*np.pi,401):
        X=np.diag(np.exp(1j*x*k))
        W=X@S@X.conj().T
        assert np.max(abs(U@W@U.conj().T-zeta*W))<1e-12
        assert np.max(abs(np.linalg.matrix_power(W,p)-np.eye(p)))<2e-12
        loops.append(W[(np.arange(p)+1)%p,np.arange(p)])
        kk=k/p
        # k parametrizes a full quotient circle.
        induced.append(np.prod(np.exp(1j*(kk+2*np.pi*np.arange(p)/p))))
        R=np.diag(zeta**(-np.arange(p)))
        V=np.diag(np.r_[np.exp(1j*p*kk),np.ones(p-1)])
        H=V@S
        assert np.max(abs(U@H@U.conj().T-zeta*H))<1e-12
        moving.append(np.linalg.det(H@S.conj().T))
    got=[wind(c) for c in np.array(loops).T]
    assert got==w and sum(got)==0 and wind(induced)==wind(moving)==1
    print('p',p,'internal blocks',got,'quotient winds',wind(induced),wind(moving))
