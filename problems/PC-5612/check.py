"""Check the two covariance maps and the sliding-count Lipschitz estimate."""
from itertools import combinations
from math import comb
import numpy as np
rng = np.random.default_rng(6425)

def embed(ell,m,j):
    basis = list(combinations(range(ell),m))
    part = list(combinations(range(ell),j))
    n,h = len(basis),len(part)
    arr = np.zeros((n,n,h,h),dtype=np.int64)
    def drop(I,S):
        U=tuple(x for x in I if x not in S)
        return part.index(U),(-1)**sum(i>s for i in U for s in S)
    for i,I in enumerate(basis):
        for y,Y in enumerate(basis):
            for S in combinations(sorted(set(I)&set(Y)),m-j):
                a,p=drop(I,S)
                b,q=drop(Y,S)
                arr[i,y,a,b]+=p*q
    return arr

for ell,m,k in [(5,3,2),(6,4,3),(7,5,3)]:
    r=m-k
    n=comb(ell,m)
    A=embed(ell,m,k)
    B=embed(ell,m,r).reshape(n*n,-1)
    sk=comb(m,k)*comb(ell-k,r)
    sr=comb(m,r)*comb(ell-r,k)
    # Contract products of basis entries by the two Wick pairings.
    Z=A.reshape(n*n,-1)
    unitary=(Z@A.swapaxes(2,3).reshape(n*n,-1).T).reshape(n,n,n,n)
    realextra=(Z@Z.T).reshape(n,n,n,n)
    def order(T):
        return T.transpose(0,3,1,2).reshape(n*n,n*n)
    assert np.array_equal(order(unitary), B@B.T)
    assert np.array_equal(order(unitary)@np.eye(n).ravel(),sr*np.eye(n).ravel())
    for axis in (0,1):
        assert np.abs(order(realextra)).sum(axis).max()<=comb(m,r)**2
    assert abs(np.linalg.norm(Z,2)**2-sk)<1e-7
    print("ell,m,k:",ell,m,k,"N:",n,"b_k, b_r:",sk,sr)
def widths(s,t,h):
    a=np.sort(s)
    b=np.sort(t)
    z=np.unique(np.r_[a,b,a-h,b-h])
    x=(z[:-1]+z[1:])/2
    def count(v):
        return np.searchsorted(v,x+h)-np.searchsorted(v,x)
    return np.sum(np.diff(z)*np.abs(count(a)-count(b))),2*np.abs(a-b).sum()
for _ in range(200):
    p=rng.standard_normal(60)
    q=p+.02*rng.standard_normal(60)
    y,b=widths(p,q,.04)
    assert y<=b+1e-10
print("Sliding-count tests:",200)
