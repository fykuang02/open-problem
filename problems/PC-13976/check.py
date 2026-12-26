"""Enumerate the transient active states with the full visited set."""
from itertools import product
from collections import defaultdict
import numpy as np
N=3
states=list(product([0,-1],repeat=N))
def transitions(x,seen,s):
    i=next(i for i,v in enumerate(x) if v>0)
    if x[i]==1:
        y=list(x);y[i]=-1
        yield s,tuple(y),seen
    # With multiple particles ignore the repeated null sleep attempts.
    for j in (i-1,i+1):
        y=list(x);y[i]-=1
        if 0<=j<N:y[j]=abs(y[j])+1
        yield (.5 if x[i]>1 else (1-s)/2),tuple(y),seen|((1<<j) if 0<=j<N else 0)
def solve(s,site):
    transient=[]
    for a in states:
        y=list(a)
        y[site]=abs(y[site])+1
        transient.append((tuple(y),1<<site))
    dest=list(product(states,range(1<<N)))
    for x,m in transient:
        for p,y,k in transitions(x,m,s):
            if max(y)>0 and (y,k) not in transient:transient.append((y,k))
    Q=np.eye(len(transient))
    R=np.zeros((len(transient),len(dest)))
    for idx,(x,m) in enumerate(transient):
        for p,y,k in transitions(x,m,s):
            if max(y)>0:Q[idx,transient.index((y,k))]-=p
            else:R[idx,dest.index((y,k))]+=p
    return np.linalg.solve(Q,R)[:len(states)].reshape((8,8,8))
for lam in (.2,1.,3.):
    s=lam/(1+lam)
    p=(1-s)*.5
    P=solve(s,1)
    A=P.sum(axis=2)
    pi=np.linalg.solve(np.eye(8)-A.T+np.ones((8,8)),np.ones(8))
    assert np.allclose(A.sum(axis=1),1)
    assert all(np.allclose(pi@solve(s,j).sum(axis=2),pi) for j in [0,2])
    for j,x in enumerate(states):
        assert pi[j]<=(1+s)**(-x.count(0))+1.e-12
        for k in (0,1):
            if x[k]==x[k+1]:continue
            y=list(x);y[k],y[k+1]=y[k+1],y[k]
            assert np.min(P[:,states.index(tuple(y)),7]-p*P[:,j,7])>=-1.e-12
    q=1-pi@P[:,:,2].sum(axis=1)
    match=max(sum(pi[j] for j,x in enumerate(states) if x[2]==u) for u in [0,-1])
    for t in range(1,6):
        M=pi@np.abs(np.linalg.matrix_power(A,t)-pi).sum(axis=1)*.5
        assert M>=1-t*q-match-1.e-12
    print("lambda, hit, all visited",lam,format(q,'.7f'),format(pi@P[:,:,7].sum(axis=1),'.7f'))
