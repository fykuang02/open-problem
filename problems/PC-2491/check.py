import os
for key in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
def eps(p):
    return -2*np.cos(p).sum(axis=-1)
def run(L):
    grid=np.array(list(np.ndindex(L,L)))*2*np.pi/L
    N=L**2
    U=20.
    w=np.exp(-.5*eps(grid))
    for ik in [0,N//2+L//2]:
        coeff=[]
        for p in grid:
            k=grid[ik]
            D=eps(grid)+eps(p+k-grid)
            h=np.diag(D)+U*np.ones((N,N))/N
            vals,X=np.linalg.eigh(h)
            masses=(X.sum(axis=0)**2/N)
            x=eps(k)
            y=vals-eps(p)
            # polynomial g(y)=y^4 with exact second divided difference
            lhs=N*((X[ik,:]**2)@(y**4)-x**4)
            rhs=4*U*x**3+U**2*(masses@(y*y+2*x*y+3*x*x))
            assert np.isclose(lhs,rhs,rtol=2e-10,atol=1e-6)
            val=U**2*masses[-1]/(vals[-1]-D[ik])**2
            assert abs(N*X[ik,-1]**2-val)<1e-11
            coeff.append(val)
        r=w@coeff/w.sum()
        assert (r<1 if ik==0 else r>1)
        print("L",L,"k/pi",ik!=0,"upper coefficient relative to n/2",round(r,7))
for L in (4,6,8):
    run(L)
