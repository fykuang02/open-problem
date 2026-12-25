"""Exact bounds and finite singular-value consistency checks."""
from fractions import Fraction as F
import numpy as np
for d,t,w,c in [(2,915,957,355),(3,870,933,236)]:
    n=d*d
    t,w,c=F(t,1000),F(w,1000),F(c,10000)
    assert w*w>=t
    x=t*(1-F(1,n))
    y=x+F(1,n)
    K=1+F(d,n-1)
    A=F(1,n+1)/(F(d,n)+(F(d+2,n+2)-F(d,n))*w)**2
    B=F(d,d-1)*(y/(y+(1-y)*K)-F(1,d))**2/x
    R=min(A,B)*(F(d+1,n+1)**2-F(1,n))*F(n+1,d*(d+1))**2
    log2lower=2*sum((F(1,3)**(2*j+1))/(2*j+1) for j in range(5))
    gain=R+R**2/3 if d==2 else 2*log2lower*R
    assert gain>c
    print('D',d,'compression coefficients',float(A),float(B),'gain >=',float(gain))
rng=np.random.default_rng(90219)
def mat(n,r):
    return rng.normal(size=(n,r))+1j*rng.normal(size=(n,r))
def sv(X):return np.linalg.svd(X,compute_uv=False)
for d in [2,3]:
    n=d*d
    for _ in range(100):
        S=mat(n,n)
        L=np.linalg.qr(mat(n,d))[0].conj().T
        R=np.linalg.qr(mat(n,d))[0]
        u,x,v=np.linalg.svd(S)
        y=sv(S[:d,:d])
        assert (x[:d]>=y-1e-10).all()
        left=sv(L@u[:,:d]@np.diag(y))
        assert (sv(L@S)>=left-1e-10).all()
        _,_,v=np.linalg.svd(L@S)
        assert (sv(L@S@R)>=sv(np.diag(left)@v[:d,:]@R)-1e-10).all()
    print('D',d,'singular comparison checks passed')
