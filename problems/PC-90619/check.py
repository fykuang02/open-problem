"""Exact one-step transition multiplicities and integer drift certificate."""
from collections import deque
from math import comb
import numpy as np
from numba import njit
from scipy.sparse import csr_matrix

W = 8
B = 2*W+5
DEN = 1 << B
SCALE = 10**7


def paths():
    # x = drop in left count, y = drop in right count, scanning backwards.
    N = 2*comb(2*W+4,W+1)
    masks = np.zeros((N,W+3),dtype=np.int32)
    weights = np.zeros(N,dtype=np.int64)
    cur = np.zeros(W+3,dtype=np.int32)
    row = 0
    def visit(x,y,bit):
        nonlocal row
        if x>W+2 or y>W:
            masks[row]=cur
            weights[row]=1 << (B-1-x-y)
            row+=1
            return
        if bit==0:
            cur[x] |= 1<<y
        visit(x+1,y,bit^1)
        visit(x,y+1,bit^1)
        if bit==0:
            cur[x] ^= 1<<y
    visit(0,0,0)
    visit(0,0,1)
    assert row==N and sum(map(int,weights))==DEN
    return masks,weights


@njit
def counts(code,masks,weights,digits):
    level=np.full(W+3,3,np.int32)
    for i in range(W+1):
        a=code%3
        code//=3
        if a==1:
            level[i]=0
        if a:
            level[i+1]=min(level[i+1],1)
            level[i+2]=min(level[i+2],2)
    out=np.zeros(3**W,dtype=np.int64)
    lost=0
    bits=np.zeros(4,np.int32)
    for r in range(len(weights)):
        bits[:]=0
        for x in range(W+3):
            bits[level[x]] |= masks[r,x]
        if bits[0]:
            best=bits[0]
            other=bits[1]
        else:
            best=bits[1]
            other=bits[2]
            lost+=weights[r]
        assert best>0
        other=other & ~best
        while (best&1)==0:
            best>>=1
            other>>=1
        j=digits[best>>1]+2*digits[other>>1]
        out[j]+=weights[r]
    return out,lost


def construct():
    masks,weights=paths()
    digits=np.array([sum(3**i for i in range(W) if m>>i&1)
                     for m in range(1<<W)],dtype=np.int32)
    queue=deque([0])
    index={0:0}
    ptr=[0];col=[];val=[];cost=[]
    while queue:
        a=queue.popleft()
        hist,lost=counts(1+3*a,masks,weights,digits)
        assert int(hist.sum())==DEN and 0<=lost<=DEN
        cost.append(int(lost))
        js=np.flatnonzero(hist)
        new=np.empty(len(js),np.int32)
        for b,j in enumerate(js):
            j=int(j)
            if j not in index:
                index[j]=len(index)
                queue.append(j)
            new[b]=index[j]
        col.append(new)
        val.append(hist[js])
        ptr.append(ptr[-1]+len(js))
    return csr_matrix((np.concatenate(val),np.concatenate(col),np.array(ptr)),shape=(len(index),len(index)),dtype=np.int64),np.array(cost,dtype=np.int64)


def main():
    P,lost=construct()
    h=np.zeros(len(lost))
    for i in range(128):
        h=(P@h+lost)/DEN
        h-=h[0]
    # The floating-point iterations propose a potential only.
    a=[int(round(x*SCALE)) for x in h]
    nums=[]
    for i,u in enumerate(a):
        v=int(lost[i])*SCALE-DEN*u
        v+=sum(int(P.data[t])*a[int(P.indices[t])]
               for t in range(P.indptr[i],P.indptr[i+1]))
        nums.append(v)
    print("width parameter",W,"row denominator",DEN,"states",len(a),"edges",P.nnz)
    print("potential range in integer units",min(a),max(a))
    print("integer residual bounds",min(nums),max(nums),"denominator",SCALE*DEN)
    print("loss upper rounded up to ppm",(10**6*max(nums)+SCALE*DEN-1)//(SCALE*DEN))
    assert 10**6*max(nums)<122003*SCALE*DEN
    assert max(nums)<=2558569687040
    assert min(a)>=-SCALE and max(a)<=SCALE

if __name__=="__main__":
    main()
