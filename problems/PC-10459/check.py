"""Synthetic tapping laws. No measured grain data."""
from itertools import product
from math import log, sqrt
import numpy as np

for t in (0.,.2):
    n=1.
    floor=1-2*t
    assert abs(t)<=.25*n and floor>0
    assert np.allclose([n-n,2*t+floor-1,t-t],[0,0,0])

states=list(product(range(2),repeat=3))
eye=np.eye(8)
y=np.eye(4)[[2*b+u for b,u,f in states]]
bmap=np.eye(2)[[b for b,u,f in states]]

def chain(rates,q):
    a=np.zeros((8,8))
    for i,(b,u,f) in enumerate(states):
        for j,(c,v,g) in enumerate(states):
            a[i,j]=(rates[f] if b!=c else 1-rates[f])*.5*(q if f!=g else 1-q)
    assert np.allclose(a.sum(0),1) and np.allclose(a.sum(1),1)
    return a

def H(x):
    z=x[x>0]
    return -np.dot(z,np.log(z))

def I(t):
    return H(t.sum(0))+H(t.sum(1))-H(t.ravel())

def measure(a):
    joint=a/8
    d=I(joint@y)-I(bmap.T@joint@y)
    floor=I(joint@y)-I(y.T@joint@y)
    assert abs(d-floor)<1e-12
    sb=H((bmap.T@joint).sum(1))
    k=2*bmap.T@joint@bmap
    loss=sb-I(k/2)
    for c in (y,bmap):
        j=c.T@joint@c
        f=H(j.ravel())-H(j.sum(1))
        dc=I(joint@y)-I(c.T@joint@y)
        z=bmap.T@c/8
        assert H(z.ravel())-H(z.sum(1))<=d+f+1e-12
        assert H(z.ravel())-H(z.sum(0))<=dc+loss+1e-12
    for n in range(1,51):
        law=bmap.T@np.linalg.matrix_power(a,n)@bmap/8
        prediction=np.linalg.matrix_power(k,n)/2
        tv=abs(law-prediction).sum()/2
        assert I(law)+1e-12>=sb-n*loss
        assert tv<=sqrt((n-1)*max(0,d)/2)+1e-12
        if n==25:
            print('S, hidden deficit, actual/predicted return', sb,d,law.trace(),prediction.trace())
            result=(law.trace(),d)
    return result

p=chain([.1,.1],.001)
q=chain([0,.2],.001)
assert np.allclose(y.T@p@y,y.T@q@y)
u,du=measure(p)
v,dv=measure(q)
assert dv>.07 and abs(du)<1e-12 and v-u>.23
