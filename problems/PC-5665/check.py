import numpy as np
from scipy.linalg import expm
from threadpoolctl import threadpool_limits

def entropy(p):
    q=np.asarray(p)
    q=q[q>1.e-14]
    return -np.sum(q*np.log2(q))

def entropy_from_block(U):
    n=len(U)//2
    s=np.clip(np.linalg.svd(U[:n,n:],compute_uv=False),0,1)
    p=(1+np.sqrt(1-s*s))/2
    return 2*entropy(np.r_[p,1-p])

def lift(U):
    n=len(U)
    basis=[[i for i in range(n) if (w>>i)&1] for w in range(2**n)]
    return np.array([[np.linalg.det(U[np.ix_(a,b)]) if len(a)==len(b) else 0
                      for b in basis] for a in basis])

with threadpool_limits(limits=1):
    for n in [2,3,12]:
        a=1/np.arange(1,n+1,dtype=float)
        d=5.**(-np.arange(1,n+1))
        u=np.array([np.sqrt(d[j]*np.prod([1-d[k]/(a[j]-a[k])
                            for k in range(n) if k!=j])) for j in range(n)])
        H=np.diag(a)+np.outer(u,u)
        np.testing.assert_allclose(np.linalg.eigvalsh(H)[::-1],a+d,atol=1.e-13,rtol=0)
        # Lanczos at the edge by QR, exact input has positive Jacobi hoppings.
        if n<=3:
            V=np.linalg.qr(np.column_stack([u*a**i for i in range(n)]))[0]
            J=V.T@np.diag(a)@V
            assert np.max(abs(np.triu(J,2)))<1.e-11
            assert np.linalg.norm((V.T@u)[1:])<1.e-12
            for t in (1.,31.,97.):
                U=expm(1j*t*np.diag(a))@expm(-1j*t*H)
                U=np.block([[U+np.eye(n),U-np.eye(n)],[U-np.eye(n),U+np.eye(n)]])/2
                q=2**n
                T=lift(U).reshape([q]*4).transpose(0,2,1,3).reshape(q*q,q*q)/q
                s=entropy(np.linalg.svd(T,compute_uv=False)**2)
                assert abs(s-entropy_from_block(U))<1.e-9
    print("rank-one spectra at 2, 3, 12 modes; six independent Fock entropies passed")
    # Remove exact odd/even multiples before evaluating the small residual phases.
    h=np.cos(np.pi*5.**(-np.arange(1,18))/4.)**2
    s1=2*entropy(np.r_[h,1-h])
    h=np.cos(2*np.pi*5.**(-np.arange(1,18))/4.)**2
    s2=2*entropy(np.r_[h,1-h])
    print("ideal sum at pi*5^m, 2pi*5^m after subtracting 2m, 0",
          round(s1,7),round(s2,7))
    print("mean per active pair",round(4-2/np.log(2),7))
