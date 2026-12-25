"""Construct the qutrit amplitudes by direct collisions for all sign assignments."""
from itertools import product
from math import comb
import numpy as np

def rot(a):
    x,y,z=a
    c=np.cos(np.linalg.norm(a));s=np.sin(np.linalg.norm(a))
    u=np.array([[0,-z,y],[z,0,-x],[-y,x,0]])/np.linalg.norm(a)
    return np.eye(3)+s*u+(1-c)*u@u

def table(t,N,h,A):
    # Encounter order for a turn starting from the final cut.
    bits=np.array(list(product((0,1),repeat=N)))
    m,r=divmod(t,N)
    y=np.zeros((len(bits),3));y[:,0]=1
    for j in range(-r,m*N):
        y=np.einsum('nij,nj->ni',A[bits[:,j%N]],y)
    W=y.reshape((2,)*N+(3,))
    out=list(range(h,N-h));inside=[j for j in range(N+1) if j not in out]
    W=W.transpose(out+inside).reshape((2**len(out),-1))/np.sqrt(2**N)
    g=np.linalg.eigvalsh(W@W.T)
    assert np.isclose(g.sum(),1.)
    rank=np.count_nonzero(g>1.e-12)
    g=g[g>1.e-15];entropy=-g@np.log(g)
    if r<=h:bound=comb(2*m+3,3)
    elif r>=N-h:bound=comb(2*m+5,3)
    else:bound=3*comb(2*m+3,3)
    if m==0 and r<=N-h:bound=min(3,bound)
    assert rank<=bound and entropy<=np.log(bound)+1.e-10
    return rank,bound,entropy

A=np.array([rot([.7,.11,-.39]),rot([.1,-.64,1.05])])
assert np.linalg.norm(A[0]@A[1]-A[1]@A[0])>0.5
N,h=11,2
for t in (2,4,10,11,12,15,21,22,23,33,90):
    rank,bound,H=table(t,N,h,A)
    print('t %2d  numerical rank %2d  function bound %4d  entropy %.6f'%(t,rank,bound,H))
