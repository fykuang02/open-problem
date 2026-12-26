"""Spin 3/2: Haar singlet projection by Legendre quadrature."""
from itertools import product
import numpy as np
from scipy.linalg import expm
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

S=1.5
h=np.array([-1.5,-.5,.5,1.5])
a=np.sqrt((S-h)*(S+h+1))
plus=np.diag(a[:-1],-1)
Y=(plus-plus.T)/(2j)
def rotate(v,x,N):
    g=expm(1j*np.arccos(x)*Y).real
    A=v.reshape((4,)*N)
    for j in range(N):
        A=np.tensordot(g,A,axes=(1,-1))
    return A.ravel()

for N in [4,6,8]:
    ids=np.array([sum(b*(4**(N-1-i)) for i,b in enumerate(t))
                  for t in product(range(4),repeat=N) if sum(t)==N*S])
    pw=4**np.arange(N-1,-1,-1)
    q=(ids[:,None]//pw)%4
    spin=h[q]
    index={x:i for i,x in enumerate(ids)}
    R=[]; C=[]; W=[]
    for i,row in enumerate(q):
        for j in range(N):
            k=(j+1)%N
            if row[j]<3 and row[k]>0:
                R.append(i)
                C.append(index[ids[i]+pw[j]-pw[k]])
                W.append(.5*a[row[j]]*a[row[k]-1])
    H=coo_matrix((W,(R,C)),shape=(len(ids),)*2).tocsr()
    H=H+H.T
    H.setdiag((spin*np.roll(spin,1,axis=1)).sum(1))
    E,V=eigsh(H,k=1,which='SA',v0=(-1.)**q[:,::2].sum(1),tol=1.e-13)
    u=V[:,0]
    dim=N//2
    angles=np.pi*2*np.arange(1,dim+1)/dim
    phase=np.exp(1j*spin[:,:dim]@angles)
    mirror=np.exp(1j*spin[:,-1:-dim-1:-1]@angles)
    states=[u,phase*u,phase*mirror*u]
    wt=np.zeros(3)
    bound=0.
    for x,w in zip(*np.polynomial.legendre.leggauss(int(N*S+1))):
        ev=[]
        for state in states:
            v=np.zeros(4**N,dtype=complex)
            v[ids]=state
            ev.append(np.vdot(v,rotate(v,x,N)).real)
        assert abs(ev[0]-1)<2.e-11 and ev[2]>=ev[1]**2-2.e-11
        wt+=np.array(ev)*w/2
        bound+=w*ev[1]**2/2
    exc=wt-np.array([abs(u@state)**2 for state in states])
    assert min(exc)>-1.e-11 and wt[2]>=bound-1.e-11
    print("N, ground E, single and paired excited singlet weights, pair total, integral bound",
          N,*(f"{v:.7f}" for v in (E[0],*exc[1:],wt[2],bound)))
