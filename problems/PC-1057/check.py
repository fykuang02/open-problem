"""Determinant-weighted sign sampling, exact enumeration check."""
import itertools
import numpy as np
for n in [3,5,7,9]:
    g=.041*np.cos(.9*np.arange(1,n))
    a=.18+.031*np.sin(1.5*np.arange(n))
    r=(max(a)+np.sqrt(max(a)**2+4*max(abs(g))))/2
    S=[1.,a[0]**2]
    for i in range(1,n):
        S.append(a[i]**2*S[-1]+g[i-1]**2*S[-2])
    Z=np.diag([1.,0.])
    backwards=[Z]
    for i in reversed(range(n)):
        G=g[i-1] if i else 0.
        A=np.array([[a[i],-G],[1.,0.]])
        B=np.array([[-a[i],-G],[1.,0.]])
        Z=(A.T@Z@A+B.T@Z@B)/2
        backwards.append(Z)
    assert np.isclose(Z[0,0]/S[-1],1.)
    prob=raw=mean=weighted=0.
    for signs in itertools.product([-1,1],repeat=n):
        v=np.array([1.,0.])
        p=1.
        for i,t in enumerate(signs):
            T=np.array([[t*a[i],-g[i-1] if i else 0.],[1.,0.]])
            w=T@v
            p*=.5*(w@backwards[n-i-1]@w)/(v@backwards[n-i]@v)
            v=w
        M=np.diag(a*signs)+np.diag(np.ones(n-1),1)+np.diag(g,-1)
        E=np.linalg.svd(M,compute_uv=False)[-1]
        assert abs(np.linalg.det(M)-v[0])<1e-11
        assert 1-r*r-1e-8<=E/abs(v[0])<=1+1e-8
        assert abs(p-v[0]**2/S[-1]/2**n)<1e-10
        prob+=p
        mean+=E**2/2**n
        weighted+=p*S[-1]*(E/v[0])**2
        raw+=v[0]**2/2**n
    assert np.allclose([prob,mean/weighted,raw/S[-1]],1.)
    print("n=%d RMS=%.8g normalized second moment=%.8f"%(n,np.sqrt(mean),mean/raw))
