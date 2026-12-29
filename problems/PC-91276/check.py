import itertools as it
import numpy as np
E=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]]).T
U=E.T/2
assert abs(round(np.linalg.det(E[:,1:]-E[:,[0]])))==16
assert np.allclose(U.T@U,np.eye(3))
for L in (3,5,9):
    G=np.zeros((L,L,L,3,3),complex)
    for v in it.product(range(L),repeat=3):
        if not any(v):continue
        z=np.r_[1,np.exp(-2j*np.pi*np.array(v)/L)]
        W=np.array([np.ones(4),z])
        P=np.eye(4)-W.conj().T@np.linalg.solve(W@W.conj().T,W)
        assert np.max(abs(P@P-P))<1.e-11
        G[v]=U.T@P@U/4
        assert abs(np.trace(G[v])-.5)<1.e-11
    D=np.fft.ifftn(G,axes=(0,1,2))
    assert abs(D.imag).max()<1.e-11
    assert abs(D.sum(axis=(0,1,2))).max()<1.e-11
    assert np.allclose(D[0,0,0],np.eye(3)*(1-L**(-3))/6)
    print('L',L,'origin trace',round(float(np.trace(D[0,0,0]).real),8))
print('predicted shell coefficient',round(np.sqrt(6)/4,9))
