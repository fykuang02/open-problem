"""Check the stopped product identity by enumerating a two-particle Markov chain."""
import numpy as np
from collections import deque
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

moves = [(1,0), (-1,0), (0,1), (0,-1)]
def H(x,y):
    return (x**4 - 6*x*x*y*y + y**4 - x*x - y*y)/32 + x/3 + y/5

def next_states(z):
    for i,(x,y,active) in enumerate(z):
        if not active:
            continue
        a,b,wake=z[1-i]
        alone=(a,b)!=(x,y)
        if alone:
            yield .7, tuple(sorted(((x,y,False),(a,b,wake))))
        for u,v in moves:
            new=(x+u,y+v)
            yield .25, tuple(sorted(((*new, True),(a,b,wake or new==(a,b)))))

def boundary(z):
    return not any(s for x,y,s in z) or any(x*x+y*y>4 for x,y,s in z)
def obs(z):
    x,y=[H(a,b) for a,b,_ in z]
    return np.array([1., x+y, x*x+y*y, (x+y)**2, x*y, float(any(a*a+b*b>4 for a,b,_ in z))])

start=((0,0,True),)*2
idx={start:0}
q=deque([start])
I,J,V,B=[],[],[],[]
while q:
    z=q.popleft()
    i=idx[z]
    assert i==len(B)
    rhs=np.zeros(6)
    rates=list(next_states(z))
    I.append(i); J.append(i); V.append(sum(k for k,_ in rates))
    for k,t in rates:
        if boundary(t):
            rhs+=k*obs(t)
        else:
            if t not in idx:
                idx[t]=len(idx)
                q.append(t)
            I.append(i); J.append(idx[t]); V.append(-k)
    B.append(rhs)
M=coo_matrix((V,(I,J)),shape=(len(idx),)*2).tocsc()
y=spsolve(M,np.array(B))
p,mean,energy,square,cross,exit_prob=y[0]
assert np.max(np.abs(M@y-B))<1e-12
assert max(abs(p-1),abs(mean),abs(cross),abs(energy-square))<1e-12
assert energy>0 and 0<exit_prob<1
print("transient states",len(idx))
print("exit probability %.9f, E(sum H)^2 %.9f, E(sum H^2) %.9f"%(exit_prob,square,energy))
print("linear and mixed product residuals below 1e-12")
