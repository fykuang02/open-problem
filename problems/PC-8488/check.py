"""Open square, unit copying rate per oriented nearest-neighbour edge."""
import numpy as np

def compute(m,mu,independent=False):
    n=m*m
    x,y=np.indices((m,m),dtype=float).reshape(2,n)-(m-1)/2
    xy=np.stack([x,y])
    adjacency=(np.sum((xy[:,:,None]-xy[:,None,:])**2,axis=0)==1).astype(float)
    H=np.diag(adjacency.sum(axis=1)+mu)-adjacency
    e,U=np.linalg.eigh(H)
    S=U[:,None,:]*U[None,:,:]
    # B_ij = sum_ab 2 U_ia U_ja U_ib U_jb / (e_a+e_b)
    B=np.sum((S@(2/(e[:,None]+e[None,:])))*S,axis=2)
    h=np.linalg.solve(B,np.ones(n))
    Q=U@((U.T*h)@U*2/(e[:,None]+e[None,:]))@U.T
    assert np.max(abs(H@Q+Q@H-2*np.diag(h)))<3e-10
    assert np.max(abs(Q.diagonal()-1))<2e-10
    assert np.all(h>=mu-1e-10) and Q.min()>-1e-10
    if independent:
        # Discrete time race between the first jumps or the first replacement.
        R=np.eye(n)
        for _ in range(50000):
            T=(adjacency@R+R@adjacency)/(H.diagonal()[:,None]+H.diagonal()[None,:])
            np.fill_diagonal(T,1.)
            if np.max(abs(T-R))<1e-14:break
            R=T
        assert np.max(abs(T-Q))<3e-9
    I=np.sum(xy**2)
    return Q.sum()/n, np.trace(xy@Q@xy.T)/I

for mu in [.002,.02,.1,1,10]:
    for m in [2,3,5,8]:
        t,r=compute(m,mu,m<=3)
        assert t>1
        if m==2:
            np.testing.assert_allclose(t,1/(mu*(1/mu+2/(mu+2)+1/(mu+4))/4),rtol=1e-10)
            np.testing.assert_allclose(r,t*mu/(mu+2),rtol=1e-10)
        print("mu = %.3f N = %2d ratios T = %.7f R = %.7f"%(mu,m*m,t,r))
