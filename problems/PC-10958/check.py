"""Examples at positive detuning, with Pauli flip amplitude one."""
import numpy as np
from scipy.linalg import eigh

delta = 1.6
rho = (1-1/np.sqrt(5))/2
sep = delta*rho/2
print("delta",delta,"half-gap in energy density",round(sep,8))
print(" L    D   vacuum mass   trace mass   sum abs of terms   rank bound")
for L in (8,10,12,14):
    even = np.arange(0,L,2)
    sites = np.arange(L)
    words = np.arange(2**L)
    words = words[(words & ((words<<1)|(words>>(L-1)))) == 0]
    X = (words[:,None]>>sites) & 1
    D = len(words)
    eye = np.eye(D)
    def local(j,mode=0,R=1):
        h = np.diag(delta*X[:,j])
        mask = (X[:,j-1]+X[:,(j+1)%L])==0
        if mode and (mode==1 or j%2):
            stride = mode
            cols = (j+stride*np.r_[1:R+1,-R:0])%L
            mask &= X[:,cols].any(axis=1)
        i = np.flatnonzero(mask)
        k = np.searchsorted(words,words[i]^(1<<j))
        h[i,k] = 1
        assert np.array_equal(h,h.T)
        return h
    def ham(mode):
        return sum(local(j,mode) for j in sites)
    H = ham(0)
    E,V = eigh(H)
    assert np.allclose(np.sum(V[0]**2*E**2),L)
    assert np.allclose(np.sum(V[0]**2*E),0)
    use = abs(E) <= L*sep
    A = local(0)
    A -= np.trace(A)/D*eye
    B = local(3)
    B -= np.trace(B)/D*eye
    terms = abs((V.T@A@V)*(V.T@B@V))
    total = terms[use[:,None]|use[None,:]].sum()/D
    upper = 2*use.mean()*np.max(abs(np.linalg.eigvalsh(A)))**2
    assert total <= upper+1e-10
    print(f"{L:2d} {D:4d} {np.sum(V[0,use]**2):12.6f} {use.mean():12.6f} {total:18.6f} {upper:12.6f}")
    if L <= 12:
        assert not np.any(ham(1)[0])
        # Exact product subspace and the return probability.
        H2 = ham(2)
        idx = np.flatnonzero(~X[:,1::2].any(axis=1))
        assert not H2[np.ix_(idx,np.setdiff1d(np.arange(D),idx))].any()
        e,v = eigh(H2[np.ix_(idx,idx)])
        omega = np.hypot(2,delta)
        for t in (0.34, 2.19, 2*np.pi/omega):
            ret = abs(np.dot(v[0]**2,np.exp(-1j*e*t)))**2
            assert abs(ret-(1-4/omega**2*np.sin(omega*t/2)**2)**(L//2)) < 1e-10
    for R in range(1,(L-2)//4+1):
        event = ~X[:,(1+2*np.r_[1:R+1,-R:0])%L].any(axis=1)
        assert event.mean() <= 2**(2*R+1)*((1+np.sqrt(5))/2)**(-4*R+2)
        assert np.isclose(np.mean(np.sum((local(1,2,R)-local(1))**2,axis=1)),
                          (event & ((X[:,0]+X[:,2])==0)).mean())
print("Spectral, freezing, revival and local flip gate checks passed.")
