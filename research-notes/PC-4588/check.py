"""Atomic interpolation and quantitative localization checks."""
import numpy as np
from scipy.optimize import linear_sum_assignment
T=1.8
rng=np.random.default_rng(102923)
start=rng.normal(size=(13,2));end=rng.normal(size=(13,2))
for eps in (1.,.1,.003,.0001):
    D=np.diag([eps,1.])
    M=np.diag([1.,eps])/(T*T+eps)
    A=np.array([[-eps,T],[-T,-1.]])
    assert np.allclose(A.T@M@A,D)
    cost=((start[:,None]-end[None])**2)@np.diag(M)
    i,j=linear_sum_assignment(cost)
    base=np.mean((np.sort(start[:,0])-np.sort(end[:,0]))**2)
    assert 0<=cost[i,j].mean()-base/(T*T+eps)<=2*eps*np.mean(start[:,1]**2+end[:,1]**2)/(T*T+eps)
    b=end[j]-start
    sep=10.
    for k in range(len(i)):
        for l in range(k):
            y=start[k]-start[l];v=b[k]-b[l]
            t=np.clip(-y@v/(v@v),0,1)
            sep=min(sep,np.linalg.norm(y+t*v))
            assert y@M@(end[j[k]]-end[j[l]])>=-1.e-12
    assert sep>0
    print("epsilon, action, min separation",*(format(a,'.8f') for a in (eps,cost[i,j].mean(),sep)))
# In 2D the probability outside radius sep/5 for width sep/(5*k)
# is exp(-k^2/2). Bound the residual by sup|b-A grad(psi)|^2 times it.
grad=np.linalg.solve(A,b.T).T
constant=(np.max(np.linalg.norm(b,axis=1))+5*np.linalg.norm(A,2)*np.max(np.linalg.norm(grad,axis=1)))**2/eps
for k in (5,10,15):
    print("width multiple and squared residual bound",k,format(constant*np.exp(-k*k/2),'.3e'))
