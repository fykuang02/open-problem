"""Independent fixed-site Taylor expansion with exact integer Hamiltonian."""
from fractions import Fraction as F
from math import factorial as fac, comb
from itertools import product
import numpy as np
from scipy.sparse import csr_matrix

def var(a,b):
    def moment(k):
        return 1-F(k,k+a)-F(k,k+b)+F(k,k+a+b)
    return moment(2)-moment(1)**2

def tail(d):
    return sum(var(a,d-a)/(fac(a)*fac(d-a))**2 for a in range(1,d))

def ladder(L,J,alpha):
    # Leg-major order, -1 means hole, 0 and 1 are the two spin states.
    # Units of leg hopping. Work with 4H to keep every entry integral.
    sites=range(L)
    pairs=list(product(sites,repeat=2))
    blocks=2**(2*L-2)
    basis=[]
    for x,y in pairs:
        for spins in product((0,1),repeat=2*L-2):
            it=iter(spins)
            basis.append(tuple(-1 if i in (x,L+y) else next(it)
                               for i in range(2*L)))
    labels={p:i for i,p in enumerate(basis)}
    bonds=[(i,i+1,True) for i in range(2*L-1) if i!=L-1]
    bonds.extend((i,i+L,False) for i in sites)
    rows,cols,values=[],[],[]
    def add(i,j,value):
        assert int(value)==value
        if value:
            rows.append(i)
            cols.append(j)
            values.append(int(value))
    for k,state in enumerate(basis):
        diag=0
        for i,j,leg in bonds:
            a,b=state[i],state[j]
            if a*b<0 or min(a,b)==-1:
                w=-4 if leg and a!=b else 0
            else:
                diag+=J if a==b else -J
                w=2*J*alpha if a!=b else 0
            if w:
                v=list(state)
                v[i],v[j]=b,a
                add(labels[tuple(v)],k,w)
        add(k,k,diag)
    H=csr_matrix((np.array(values,dtype=np.int64),(rows,cols)),
                 shape=(len(basis),len(basis)))
    assert (H-H.T).nnz==0
    return H,pairs,blocks

def exact(J,alpha):
    L=5
    mid=L//2
    order=8
    H,pairs,B=ladder(L,J,alpha)
    norm=int(abs(H).sum(axis=1).max())
    # Absolute trace bound for unfactored dot products. After these, use
    # Python integers for binomials and Fraction for probabilities.
    assert norm**order*B<2**63
    init=np.zeros((H.shape[0],B),dtype=np.int64)
    start=B*pairs.index((mid,mid))
    init[start:start+B]=np.eye(B,dtype=np.int64)
    powers=[init]
    for k in range(order):
        powers.append(H@powers[-1])
    probs={}
    marg={}
    for n in range(0,order+1,2):
        nums=[0]*len(pairs)
        for j in range(n+1):
            products=(powers[j]*powers[n-j]).reshape(len(pairs),B*B).sum(axis=1)
            sign=(-1)**(n//2+j)
            for k,q in enumerate(products):
                nums[k]+=sign*comb(n,j)*int(q)
        for k,(a,b) in enumerate(pairs):
            probs[n,a,b]=F(nums[k],4**n*fac(n)*B)
        assert sum(probs[n,a,b] for a,b in pairs)==int(n==0)
        for a in range(L):
            marg[n,a]=sum(probs[n,a,b] for b in range(L))
            assert marg[n,a]==sum(probs[n,b,a] for b in range(L))
    def C(n,x,y):
        return probs[n,x,y]-sum(marg[j,x]*marg[n-j,y] for j in range(0,n+1,2))
    g=(1+2*alpha**2)*J**2/16
    for n in (0,2,4):
        assert not any(C(n,x,y) for x,y in pairs)
    out={}
    for n in (6,8):
        for d in range(L):
            out[n,d]=sum(C(n,x,y) for x,y in pairs if x-y==d)
    assert C(6,mid+1,mid+1)==g/9
    assert C(6,mid+1,mid-1)==-g/18
    assert [out[6,j] for j in range(5)]==[g/3,-g/9,-g/18,0,0]
    assert out[8,3]==-g*tail(3)
    assert out[8,4]==0
    print('J',J,'alpha',alpha,'[s^6] E0',out[6,0],
          '[s^6] E1',out[6,0]+2*out[6,1],'[s^8] E2',-2*out[8,3])

if __name__=='__main__':
    for d in range(2,7):
        print('B',d,tail(d))
    for J,alpha in ((1,F(0)),(1,F(1,2)),(1,F(1)),(2,F(3,2))):
        exact(J,alpha)
