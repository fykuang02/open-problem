"""Integer enclosures of the first two full PXP revivals on periodic rings.
Sparse CSR int64 products, no floating point in the certification conditions."""
from math import factorial,isqrt
import numpy as np
from scipy.sparse import csr_matrix
from fractions import Fraction as F

S=2**48
K=32
steps=103
def words(n):
    x,y=np.array([0],np.int64),np.array([1],np.int64)
    for i in range(1,n): x,y=np.concatenate((x,y)),x+(1<<i)
    return np.concatenate((x,y[(y&1)==0]))
def orbit(n):
    allw=words(n)
    mask=(1<<n)-1
    def rotate(x):return ((x<<2)&mask)|(x>>(n-2))
    def rep(x):
        p=x
        for _ in range(n//2-1):
            x=rotate(x)
            p=np.minimum(p,x)
        return p
    u,c=np.unique(rep(allw),return_counts=True)
    rows=[];cols=[]
    for j in range(n):
        flippable=(u&((1<<((j+1)%n))|(1<<((j-1)%n))))==0
        a=np.flatnonzero(flippable)
        b=np.searchsorted(u,rep(u[a]^(1<<j)))
        rows.extend(a);cols.extend(b)
    signs=np.array([1 if (int(x).bit_count()+n//2)%2 else -1 for x in u])
    A=csr_matrix((signs[rows],(rows,cols)),shape=(len(c),len(c)),dtype=np.int64)
    assert (A.multiply(c[:,None])+A.T.multiply(c[None,:])).nnz==0
    alt=mask//3
    score=[(int(x)&alt).bit_count()-(int(x)&(mask^alt)).bit_count() for x in u]
    init=score.index(n//2)
    assert c[init]==1
    return len(allw),A,init,[int(v)*r for v,r in zip(c,score)]
def check(n):
    D,A,a,weights=orbit(n)
    perstep=2*F(n,10)**(K+1)/factorial(K+1)+F(21*K*(1+isqrt(D)),S)
    E=2*steps*perstep
    assert E<F(1,10000)
    em=3*E
    ed=3*n*em
    x=np.zeros(len(weights),dtype=np.int64)
    x[a]=S
    data=[]
    for k in range(steps+1):
        v=A@x
        w=[r*t for r,t in zip(x.tolist(),weights)]
        m=F(2*sum(r*t for r,t in zip(x.tolist(),w)),n*S*S)
        d=F(4*sum(r*t for r,t in zip(v.tolist(),w)),n*S*S)
        data.append((m,d))
        if k==steps:break
        term=x
        y=x.copy()
        for j in range(1,K+1):
            assert np.max(np.abs(term))<32*S
            term=(A@term)//(10*j)
            y+=term
        x=y
    roots=[]
    for k,((m,d),(p,f)) in enumerate(zip(data,data[1:])):
        # linear interpolation differs from truth by <= max|m''| h^2/8
        concave=min(m,p)-em-F(1,400)>F(1,2)
        convex=max(m,p)+em+F(1,400)<-F(1,2)
        if not (concave or convex):
            assert (d>ed+F(1,10) and f>ed+F(1,10)) or (d<-ed-F(1,10) and f<-ed-F(1,10)),(n,k,float(d),float(f))
        else:
            assert (k==0 or abs(d)>ed) and abs(f)>ed
            if d>ed and f<-ed:
                # supporting tangents on a concave interval
                b=(p+em-(f-ed)/10-(m+em))/(d+ed-(f-ed))
                assert 0<b<F(1,10)
                hi=min(max(m,p)+em+F(1,400),m+em+(d+ed)*b)
                lo=max(m,p)-em
                roots.append(('+',k,int(10**6*lo),1+int(10**6*hi)))
            if d<-ed and f>ed:roots.append(('-',k))
    assert [x[0] for x in roots]==['-','+','-','+']
    print(n,D,len(weights),roots,flush=True)
if __name__=='__main__':
    assert __debug__
    for n in [12,14,16,18,20,22,24,26,28,30]:check(n)
