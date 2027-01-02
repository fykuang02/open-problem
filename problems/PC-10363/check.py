"""Test the cost pullback on a nonuniform chart and exact scale balances."""
import numpy as np
from fractions import Fraction as F
k=.037
a=np.array([.72,-.38])
R=4.
beta=3.7
def b(X):
    return 1+k*X[:,0]
def chart(X):
    return np.column_stack((X[:,0],b(X)*X[:,1]))
def phi(X):
    Z=chart(X)+a
    return np.column_stack((Z[:,0],Z[:,1]/b(Z)))
def derivative(X):
    d=np.zeros((len(X),2,2))
    d[:,0,0]=1
    d[:,1,0]=k*(X[:,1]-phi(X)[:,1])/b(phi(X))
    d[:,1,1]=b(X)/b(phi(X))
    return d
def v(X):
    r=np.linalg.norm(X,axis=1)
    return -X*(np.exp(-(r-R)**2)/r)[:,None]
def w(X):
    return np.linalg.solve(derivative(X),v(phi(X))[:,:,None])[:,:,0]
def energy(X):
    i,j=np.triu_indices(len(X),1)
    trap=np.pi*(np.sum(X*X)/2+k*np.sum(X[:,0]**3)/3)
    return trap-np.log(np.linalg.norm(X[i]-X[j],axis=1)).sum()
def cost(X):
    return beta*(energy(phi(X))-energy(X))-np.log(np.linalg.det(derivative(X))).sum()
def diff(f,X,V):
    h=.0002
    return (8*(f(X+h*V)-f(X-h*V))-f(X+2*h*V)+f(X-2*h*V))/(12*h)
def score(X,fun):
    i,j=np.triu_indices(len(X),1)
    V=fun(X)
    r=X[i]-X[j]
    force=-(np.sum(r*(V[i]-V[j]),axis=1)/np.sum(r*r,axis=1)).sum()
    force+=np.pi*((X*V).sum()+k*(X[:,0]**2*V[:,0]).sum())
    div=sum(diff(fun,X,E)[:,idx].sum()for idx,E in enumerate(np.eye(2)))
    return beta*force-div
rng=np.random.default_rng(10363)
res=[]
for sample in range(12):
    theta=np.arange(9)*(2*np.pi/9)+rng.uniform(-.08,.08,9)
    X=np.column_stack([np.cos(theta),np.sin(theta)])*rng.uniform(2,6,(9,1))
    Y=phi(X)
    assert np.max(abs(chart(Y)-chart(X)-a))<1.e-13
    assert np.max(abs(b(Y)*np.linalg.det(derivative(X))-b(X)))<1.e-13
    err=abs(score(Y,v)-score(X,w)-diff(cost,X,w(X)))
    res.append(err)
assert max(res)<1.e-6
print('chart, weighted Jacobian and score pullback: 12 cases; error below 1e-6')
for i in range(751,1000):
    alpha=F(i,1000)
    epsilon=(2*alpha-F(3,2))/2
    t=1-alpha+epsilon
    lam=alpha-1
    assert 1-t<alpha and 2*t<2*alpha-1 and lam+t<2*alpha-1
    assert lam+F(1,2)<2*alpha-1 and 2*lam+1==2*alpha-1
    assert 2*(t-lam)<1
print('249 rational exponents passed the smoothing, cost and net-size tests')
