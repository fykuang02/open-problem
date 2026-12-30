"""Exact affine speed certificates proposed by a small floating point eigenproblem."""
from math import comb,isqrt
from fractions import Fraction as F
import numpy as np
def run(q,goal):
    words=[(i,j) for i in range(q+1) for j in range(q+1) if min(i,j)<q]
    d=len(words)
    v=[(q-i)*(q-j) for i,j in words]
    size=[comb(q,i)*comb(q,j) for i,j in words]
    # Matrix 2 q^2 K for the positive conjugate of i[sum X /2,V], quotient by permutations
    M=[[0]*d for _ in words]
    for a,(i,j) in enumerate(words):
        for u,w,mul in [(i+1,j,q-i),(i-1,j,i),(i,j+1,q-j),(i,j-1,j)]:
            if mul and (u,w) in words:
                b=words.index((u,w))
                M[a][b]=mul*abs(v[b]-v[a])
    # diagonal +/- r V with r=k/10; multiplied matrix 10 q^2
    S=5*np.array(M)*np.sqrt(np.array(size)[:,None]/np.array(size)[None,:])
    assert np.max(np.abs(S-S.T))<1e-11
    lines=[]
    for k in range(-180,181):
        K=S-k*np.diag(v)
        z=np.linalg.eigh(K)[1][:,-1]/np.sqrt(size)
        x=[max(1,round(abs(float(u))*10**25)) for u in z]
        # Collatz upper bound verified exactly by rows, include deleted all-full vertex
        p=max([F(0)]+[F(5*sum(m*t for m,t in zip(row,x))-k*w*r,r*10*q*q) for row,w,r in zip(M,v,x)])
        lines.append((k,(10**8*p).__ceil__()))
    B=10000
    cost=0
    for i in range(B-goal,B):
        # upper speed everywhere in p in [i/B,(i+1)/B], in units 1e-8
        speed=min(b+k*1000*(i+(k>0)) for k,b in lines)
        assert speed>0
        cost+=(10**12)//speed    # 1e8 time units per bin
    print('N',2*q,'F',goal/B,'lower bound in 1e-8 units',cost)
    return cost
if __name__=='__main__':
    a=run(2,9999)
    b=run(3,9995)
    c=run(4,9990)
    d=run(4,9900)*100//98
    print('tier 3 one-sided robust lower bound',d,'sum',a+b+max(c,d))
