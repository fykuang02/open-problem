"""Exact momentum blocks at small L, using the Sz=0 representatives."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import numpy as np
from scipy.sparse import coo_matrix
from itertools import product

def matrix(L,g):
    words=[w for w in product(range(-1,2),repeat=L) if sum(w)==0]
    index={w:i for i,w in enumerate(words)}
    row,col,val=[],[],[]
    for j,w in enumerate(words):
        for a in range(L):
            b=(a+1)%L
            # Cartesian permutation plus 3*(g-1) times singlet projector,
            # in the magnetic basis, suppressing the additive g per bond.
            v=list(w)
            v[a],v[b]=v[b],v[a]
            row.append(index[tuple(v)])
            col.append(j)
            val.append(1.)
            if w[a]+w[b]==0:
                for m in range(-1,2):
                    v[a],v[b]=m,-m
                    row.append(index[tuple(v)])
                    col.append(j)
                    val.append((g-1)*(-1.)**(w[a]-m))
    H=coo_matrix((val,(row,col)),shape=(len(words),)*2).tocsr()
    orbits=[]
    seen=set()
    for w in words:
        if w in seen: continue
        orb=[]
        while w not in seen:
            orb.append(index[w])
            seen.add(w)
            w=w[-1:]+w[:-1]
        orbits.append(orb)
    def basis(l):
        a,b,c=[],[],[]
        n=0
        for orb in orbits:
            d=len(orb)
            if (d*l)%L: continue
            a+=orb
            b+=[n]*d
            c+=list(np.exp(-2j*np.pi*l*np.arange(d)/L)/np.sqrt(d))
            n+=1
        return coo_matrix((c,(a,b)),shape=(len(words),n)).tocsr()
    return H,basis,np.array(words)

def run(L,g):
    H,basis,words=matrix(L,g)
    v=basis(0)
    w,U=np.linalg.eigh((v.conj().T@H@v).toarray())
    psi=v@U[:,0]
    e=w[0]
    q=L//3
    for l in range(1,L//2+1):
        v=basis(l)
        w,U=np.linalg.eigh((v.conj().T@H@v).toarray())
        assert w[0]>=e-1e-9
        if l==q:
            gap=min(x-e for x in w if x>e+1e-8)
            V=v@U
            energies=w
    def excite(l):
        F=(words**2-2/3)@np.exp(-2j*np.pi*l*np.arange(L)/L)/np.sqrt(L)
        return psi*F
    u=excite(q)
    a=V.conj().T@u
    assert np.linalg.norm(u-V@a)<1e-9
    S=np.sum(abs(a[energies>e+1e-8])**2)
    neighbors=sum(np.linalg.norm(excite(l))**2 for l in (q-1,q+1))
    curvature=2*S-neighbors
    assert gap*S<=(np.vdot(u,H@u)-e*np.vdot(u,u)).real+1e-9
    print("%d %.2f %.8f %.8f %.8f"%(L,g,gap,S,curvature))

print("L gamma strict_gap S_inelastic(q) three_point_difference")
for L in (3,6,9):
    for g in (1.1,2.):
        run(L,g)
