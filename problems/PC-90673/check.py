"""Trial vector search followed by an integer norm certificate, PC-90673 V=3/2 W=1. Adapted from the XXZ certificate developed for PC-90668."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from scipy.sparse import coo_matrix
def basis(n):
    # Canonical translate has first site nonidentity.
    s=np.arange(1,4**n,dtype=np.int64)
    s=s[s%4!=0]
    for bit in (1,2,3):
        v=np.zeros_like(s)
        for j in range(n):
            v^=((s>>(2*j))&3)==bit
        s=s[v==(bit==3)]
    return s
def comm(n):
    base=basis(n)
    rows=[];cols=[];vals=[]
    for k in range(n+2):
        for a,v,h in ((1,-8,1),(2,-8,1),(3,6,1),(3,4,2)):
            words=16*base
            i=(words>>(2*k))&3
            j=(words>>(2*k+2*h))&3
            x=(i!=0)&(i!=a)
            y=(j!=0)&(j!=a)
            idx=np.where(x^y)[0]
            t=np.where(x[idx],i[idx],j[idx])
            val=np.where((t-a)%3==1,-v,v)
            p=words[idx]^((1+4**h)*a<<(2*k))
            for _ in range(4):
                p=np.where((p&3)==0,p//4,p)
            rows.append(p);cols.append(idx);vals.append(val)
    rows=np.concatenate(rows)
    distinct,dest=np.unique(np.r_[rows,9,6],return_inverse=True)
    D=coo_matrix((np.concatenate(vals),(dest[:-2],np.concatenate(cols))),
                 shape=(len(distinct),len(base)),dtype=np.int64).tocsr()
    D.sum_duplicates()
    b=np.zeros(D.shape[0],dtype=np.int64)
    b[dest[-2:]]=[1,-1]
    return D,b
def bound(n,steps):
    M,b=comm(n)
    A=M.astype(float)
    r=b.astype(float)
    x=np.zeros(M.shape[1])
    s=A.T@r
    d=s.copy()
    t=s@s
    for i in range(steps):
        q=A@d
        alpha=t/(q@q)
        x+=alpha*d
        r-=alpha*q
        s=A.T@r
        u=s@s
        d=s+(u/t)*d
        t=u
    # Exact evaluation. The row sum bound excludes any signed 64-bit overflow.
    scale=10**7
    assert np.isfinite(x).all() and max(abs(x))<100
    p=np.rint(x*scale).astype(np.int64)
    assert int(abs(M).sum(axis=1).max())*int(abs(p).max())+scale<2**62
    z=b*scale-M@p
    num=sum(int(a)**2 for a in z)
    den=4*scale**2
    assert 500*num < 99*den
    print('Range',n,'steps',steps,'matrix',M.shape)
    print('Tracial upper bound < 99/500 certified in integers.')
if __name__=='__main__':bound(11,105)
