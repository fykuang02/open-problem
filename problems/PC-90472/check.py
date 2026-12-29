"""Direct projective Hessian test in Slater coordinates. Requires NumPy."""
from itertools import combinations
from math import comb,sqrt
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import numpy as np


def basis(m,k):
    return [sum(1<<i for i in v) for v in combinations(range(2*m),k)]


def sign(a,b):
    if a&b:
        return 0
    k=0
    while a:
        bit = a&-a
        k += (b&(bit-1)).bit_count()
        a -= bit
    return 1-2*(k%2)


def check(m,n,even=False):
    d=m if even else m-1
    p=(1,n-1,m-n) if even else (1,n-2,m-n)
    singles=[0,0,0] if even else [1,2,0]
    full=(1<<(2*m))-1
    ys=[basis(m,2*j+int(h!=0)) for j,h in zip(p,singles)]
    ids=[{v:i for i,v in enumerate(y)} for y in ys]
    vecs=[]
    for j,h,lookup in zip(p,singles,ids):
        x=np.zeros(len(lookup))
        for picks in combinations(range(m-d,m),j):
            x[lookup[h+sum(3<<(2*i) for i in picks)]]=1/sqrt(comb(d,j))
        vecs.append(x)
    maps=[np.linalg.qr(x[:,None],mode='complete')[0][:,1:] for x in vecs]
    N=np.cumsum([0]+[len(y)-1 for y in ys])
    R=np.zeros((N[-1],N[-1]))
    val=sqrt(n*(m-n+1)/m if even else (n-1)*(m-n+1)/(m-1))
    for i,j in combinations(range(3),2):
        k=3-i-j
        S=np.zeros((len(ys[i]),len(ys[j])))
        for a,mask in enumerate(ys[i]):
            for t in np.flatnonzero(vecs[k]):
                mask_k=ys[k][t]
                if mask&mask_k:
                    continue
                mask_j=full^(mask|mask_k)
                z=[0,0,0]
                z[i],z[j],z[k]=mask,mask_j,mask_k
                S[a,ids[j][mask_j]]=sign(z[0],z[1])*sign(z[0]|z[1],z[2])*vecs[k][t]
        assert abs(vecs[i]@S@vecs[j]-val)<1e-12
        R[N[i]:N[i+1],N[j]:N[j+1]]=maps[i].T@S@maps[j]/val
    h=np.linalg.eigvalsh(R+R.T)
    gaps=np.sort(np.hstack((1-h,1+h)))
    dim=comb(2*d,2)-1+(0 if even else 8*d+2)
    assert abs(gaps[:dim]).max()<1.e-10 and gaps[dim]>1.e-5
    print("all even" if even else "two odd", "m,n",m,n,"real projective nullity",dim,"first positive",f"{gaps[dim]:.8f}")


if __name__=="__main__":
    for pair in ((4,3),(5,3),(5,4),(6,4)):
        check(*pair)

    for pair in ((3,2),(4,3),(5,3)):
        check(*pair,even=True)
