"""Finite periodic checks at k=pi/2 with S=1 and M=0."""
import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigh

def ring(L):
    mask = (1<<L)-1
    basis = np.array([w for w in range(1<<L) if w.bit_count()==L//2])
    z = 1-2*((basis[:,None]>>np.arange(L))&1)
    index = {w:i for i,w in enumerate(basis)}
    ix,iy,v = [],[],[]
    seen = set()
    col = 0
    for w in basis:
        if w in seen:
            continue
        orb = [w]
        while True:
            s = ((orb[-1]<<1)&mask)|(orb[-1]>>(L-1))
            if s==w:
                break
            orb.append(s)
        seen.update(orb)
        if len(orb)%4:
            continue
        for i,s in enumerate(orb):
            ix.append(index[s])
            iy.append(col)
            v.append((-1j)**i / np.sqrt(len(orb)))
        col+=1
    U = sp.csc_matrix((v,(ix,iy)),shape=(len(z),col))
    def make(weights,quad=False):
        diag = np.zeros(len(z))
        ix,iy,v=[],[],[]
        for i in range(L):
            for j in range(i+1,L):
                c = weights[min(j-i,L+i-j)]
                if c==0:
                    continue
                diag += c*z[:,i]*z[:,j]*(2 if quad else 1)/4
                a, = np.nonzero(z[:,i]!=z[:,j])
                b = np.searchsorted(basis,basis[a]^((1<<i)+(1<<j)))
                ix.append(a)
                iy.append(b)
                v.append(np.full(len(a),(-1 if quad else 1)*c/2))
        M = sp.csc_matrix((np.concatenate(v),(np.concatenate(ix),np.concatenate(iy))),shape=(len(z),len(z))) + sp.diags(diag)
        if quad:
            M /= np.sqrt(6)
        return (U.conj().T @ (M @ U)).toarray()
    J2 = np.eye(col)*(.75*L)+make(np.full(L,2.))
    e,V = eigh(J2)
    assert np.max(abs(e-(np.round(np.sqrt(1+4*e))**2-1)/4))<1e-8
    P = V[:,abs(e-2)<1e-7]
    D = P.shape[1]
    H = make([0.,-1.,-3.]+[0.]*L)
    assert np.max(abs(H@J2-J2@H)) < 1e-9
    E,F = eigh(P.conj().T @ H @ P)
    P = P @ F
    omega = abs(E[:,None]-E)
    B = P.conj().T @ make([0.,1.]+[0.]*L,True) @ P / np.sqrt(L)
    mass = abs(B)**2 / D
    m0,m2,m4 = (np.sum(mass*omega**p) for p in (0,2,4))
    assert m0*m4 + 1e-12 >= m2**2
    d = mass[omega<1e-8].sum()
    width = 5.
    keep = (omega>1e-8)&(omega<=width)
    if keep.sum():
        height = (abs(B)**2)[keep].mean()*D
        assert abs(height*keep.mean()-mass[keep].sum())<1e-12
    m=L//4
    T = P.conj().T @ make(np.maximum(1-np.arange(L)/m,0.),True) @ P / np.sqrt(L*m)
    assert abs(np.vdot(B,T).imag)<1e-10
    mu = np.vdot(B,T).real / D
    speed = np.linalg.norm(T*omega)/np.sqrt(D)
    bound = np.sqrt(m0)*speed/width + np.linalg.norm(T)/np.sqrt(D)*np.sqrt(mass[omega<=width].sum())
    assert abs(mu) <= bound + 1e-10
    print(f"{L:2} {D:3} {m0:.8f} {d:.8f} {m2:.8f} {m4:.8f} {mu:.8f} {speed:.8f}")
print(" L   D m0         static     m2         m4         overlap    speed")
for n in (8,12,16):
    ring(n)
print("Reference m0 limit",1/40)
print("Block and paired-trial checks passed. No plateau fit.")
