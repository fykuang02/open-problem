"""Offline validation of the single cut and transfer formulas. Python + NumPy."""
from itertools import product
import numpy as np

rng = np.random.default_rng(9834)
I = np.eye(2)
H = np.array([[1., 1.], [1., -1.]])/np.sqrt(2)
lam = 0.71
b = (1-lam)**2/4
m = 3

def haar():
    a = rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    q,r = np.linalg.qr(a)
    return q * (r.diagonal()/np.abs(r.diagonal()))

def noise(a):
    a = a.reshape((2,)*4)
    return (lam**2*a.reshape(4,4) + (1-lam)**2*np.trace(a.reshape(4,4))*np.eye(4)/4
            + lam*(1-lam)*(np.kron(I/2, np.einsum('ijil->jl',a))
                          + np.kron(np.einsum('ijkj->ik',a),I/2)))

def arrays(uu,vv):
    aa = [noise(np.outer(u[:,0],u[:,0].conj())) for u in uu]
    ee = [[v.conj().T@noise(np.diag(row))@v for row in np.eye(4)] for v in vv]
    return aa,ee

def row_transfer(a,e):
    return np.einsum('ijkl,lnjp->npki',e.reshape((2,)*4),a.reshape((2,)*4)).reshape(4,4)

def both(uu,vv):
    aa,ee = arrays(uu,vv)
    full = aa[0]
    for a in aa[1:]:
        full = np.kron(full,a)
    # Full contraction in order R_last,L_1,R_1,L_2,...,R_{m-1},L_m.
    w = [2*m-1]+list(range(2*m-1))
    full = full.reshape((2,)*(4*m)).transpose(w+[2*m+i for i in w]).reshape(full.shape)
    exact,ring,cut = [],[],[]
    for ys in product(range(4),repeat=m):
        eall = np.ones((1,1))
        mat = np.eye(4)
        for i,y in enumerate(ys):
            e = ee[i][y]
            eall = np.kron(eall,e)
            mat = row_transfer(aa[i],e)@mat
        exact.append(np.einsum('ij,ji->',eall,full))
        ring.append(np.trace(mat))
        cut.append(I.ravel()@mat@I.ravel()/2)
    assert np.allclose(ring,exact,atol=1e-13,rtol=0)
    p,q = np.real(ring),np.real(cut)
    assert abs(p.sum()-1)+abs(q.sum()-1)<1e-12
    assert np.allclose(p.reshape(4,-1).sum(0),q.reshape(4,-1).sum(0))
    assert (p/q>=b).all() and (p/q<=1/b).all()
    return p,q

def pressure(q,t):
    return np.log(np.mean((q*len(q))**t))

uu,vv = [haar() for _ in range(m)],[haar() for _ in range(m)]
p,q = both(uu,vv)
tvals = np.linspace(0,1,201)
upper = min(np.exp(pressure(q,t)) for t in tvals)
overlap = np.minimum(q,1/q.size).sum()
assert overlap <= upper+1e-14
print(f"m={m}, lambda={lam}, ring/cut range {min(p/q):.8f} {max(p/q):.8f}")
print(f"cut overlap {overlap:.8f}, grid Chernoff upper bound {upper:.8f}")
uu[0]=uu[1]=vv[1]=np.eye(4)
_,q0 = both(uu,vv)
vv[1] = np.kron(H,H)
_,q1 = both(uu,vv)
biased = np.array([1+lam**2,1-lam**2])/2
gap = pressure(q1,.5)-pressure(q0,.5)
assert abs(gap+2*pressure(biased,.5))<1e-12
print(f"projected-environment pressure gap at t=1/2 {gap:.8f}")
print("Full density vs transfer, cut, and local gap checks passed.")
