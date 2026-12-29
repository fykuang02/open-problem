import os
for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
U=28.
beta=.25
L=6
N=L*L
grid=np.array(list(np.ndindex(L,L)))
def eps(p):
    return -2*np.cos(p*(2*np.pi/L)).sum(axis=-1)
def sector(K):
    D=eps(grid)+eps(K-grid)
    E,V=np.linalg.eigh(np.diag(D)+U*np.ones((N,N))/N)
    return D,E,V
for q in np.array([[0,0],[1,0],[2,1],[3,3]]):
    shift=(grid+q)%L
    a=shift[:,0]*L+shift[:,1]
    B=0.
    for K in grid:
        D,E,V=sector(K)
        F,R,W=sector(K+q)
        vec=W[:,-1]
        x=.5*(vec[a]-vec)
        direct=np.sum(np.exp(-beta*E[R[-1]-E>16])*(x@V[:,R[-1]-E>16])**2)
        assert abs(x@V[:,-1])<1e-12
        z=U*np.mean(vec)
        phi=z/(R[-1]-F)
        assert np.max(abs(phi-vec))<1e-12
        val=np.exp(-beta*D)@((phi[a]-phi)**2)/4
        assert abs(val-direct)<1e-12
        B+=val/N
    s=np.sum(np.sin(q*np.pi/L)**2)
    assert 4*np.exp(-8*beta)*(U-8)**2*s/(U+16)**4<=B<=4*np.exp(8*beta)*U**2*s/(U-8)**4
    print("q/(2pi/L)",q.tolist(),"B",round(B,9))
