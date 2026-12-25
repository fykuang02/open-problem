"""Direct determinant comparison in the site basis and auxiliary bounds."""
import itertools as it
import math
import numpy as np
from scipy.special import jv
rng=np.random.default_rng(4542)
n=8
H=np.diag(rng.uniform(-6,6,n))+np.diag(np.ones(n-1),1)+np.diag(np.ones(n-1),-1)
U=np.linalg.eigh(H)[1]
basis=list(it.combinations(range(n),4))
idx={x:i for i,x in enumerate(basis)}
def slater(cols):
    return np.array([np.linalg.det(U[list(s)][:,cols]) for s in basis])
def exterior(i):
    v=U[:,i].copy()
    v[2:6]=0
    return v/np.linalg.norm(v)
for i,j in it.combinations(range(5),2):
    f,g=exterior(i),exterior(j)
    T=np.zeros((len(basis),len(basis)))
    for b,s in enumerate(basis):
        for pos,x in enumerate(s):
            mid=list(s)
            mid.remove(x)
            for y in range(n):
                if y in mid: continue
                target=tuple(sorted(mid+[y]))
                T[idx[target],b]+=(-1)**(pos+target.index(y))*g[x]*f[y]
    left,right=slater([5,6,7,i]),slater([5,6,7,j])
    expected=abs(U[:,i]@f)*abs(U[:,j]@g)
    assert abs(abs(left@T@right)-expected)<1e-12
    assert np.linalg.norm(T,2)<1+1e-12
for m in range(4,15):
    for k in range(1,m):
        balls=[0]*(k+1)
        for s in it.combinations(range(m),k):
            balls[sum(v>=k for v in s)]+=1
        assert balls==[math.comb(k,i)*math.comb(m-k,i) for i in range(k+1)]
print("Disconnected exterior swaps and all weight slices through m=14 passed.")
for t in [2,6,14,40,100]:
    val=np.sqrt(2*np.sum(jv(np.arange(t,32*t+1),2*t)**2))
    assert val-.01>.25
    print("time and clean annulus norm",t,"%.7f"%val)
