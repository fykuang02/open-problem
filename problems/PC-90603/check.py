"""Finite state and entropy checks. The estimates in the proof are asymptotic."""
from itertools import product
import numpy as np


def reachable(x):
    return all(x[j] <= x[i]+1 for j in range(len(x)) for i in range(j))


def turn(x,i,c):
    y=list(x)
    if i==0:
        if y[0]<c:
            y[0]+=1
    elif i==len(x):
        if y[-1]:
            y[-1]-=1
    elif y[i-1]>y[i]:
        y[i-1]-=1
        y[i]+=1
    return tuple(y)


def stationary(N,c,alpha,beta):
    states=[x for x in product(range(c+1),repeat=N) if reachable(x)]
    index={x:j for j,x in enumerate(states)}
    A=np.zeros((len(index),len(index)))
    cuts=np.zeros((len(index),N+1))
    for j,x in enumerate(states):
        for i,rate in enumerate([alpha]+[1.]*(N-1)+[beta]):
            y=turn(x,i,c)
            assert reachable(y)
            if x!=y:
                A[j,index[y]]+=rate
                A[j,j]-=rate
                cuts[j,i]=rate
    B=A.T.copy()
    B[-1]=1.
    p=np.linalg.solve(B,np.eye(len(index))[-1])
    assert p.min()>-1.e-10 and abs(p@A).max()<1.e-10
    currents=p@cuts
    assert np.ptp(currents)<1.e-10
    block=p@np.array([sum(x[j]!=x[i] for i in range(N) for j in range(i))/
                      (N*(N-1)) for x in states])
    defect=0.
    for x,j in index.items():
        for i in range(N-1):
            if x[i]!=x[i+1]:
                y=x[:i]+(x[i+1],x[i])+x[i+2:]
                defect+=(np.sqrt(max(p[j],0))-np.sqrt(max(p[index[y]],0) if y in index else 0))**2
    print(f"c={c} N={N} rates=({alpha:g},{beta:g}) states={len(index)} "
          f"J={currents[0]:.8f} random-pair={block:.8f} swap-defect={defect:.8f}")


def structural_checks(c,N):
    count=0
    for x in product(range(c+1),repeat=N):
        if not reachable(x):
            continue
        assert all(reachable(turn(x,i,c)) for i in range(N+1))
        assert sum(x[i]-x[i+1]>=2 for i in range(N-1))<=c
        for i in range(N):
            if x[i]>=2:
                assert min(x[:i+1])>=1
        f=np.bincount(x,minlength=c+1)/N
        adj=f[:-1]@f[1:]
        assert adj<=f[::2].sum()*f[1::2].sum()+1e-14
        count+=1
    print(f"c={c} N={N}: {count} ordered-support words, reachability and parity bounds passed")


if __name__=="__main__":
    for c in (1,2,3,4):
        structural_checks(c,7)
        for alpha,beta in ((.23,.63),(.47,.47),(1.,1.)):
            stationary(4,c,alpha,beta)
