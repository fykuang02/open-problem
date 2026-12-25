import numpy as np
from itertools import permutations
from math import prod

def H(sites):
    N=2**len(sites)
    h=np.zeros((N,N))
    for x in range(N):
        for j,y in enumerate(sites):
            h[x^(1<<j),x]=sum(2.**(-abs(y-z)) for i,z in enumerate(sites)
                              if i!=j and (x>>i)&1)
    assert np.array_equal(h,h.T)
    return h
def paths(k):
    return sum(prod(sum(4.**(-abs(i-j)) for i in (0,)+p[:l])
                    for l,j in enumerate(p))
               for p in permutations(range(1,k+1)))
def step(h,c):
    return h@c-c@h
def x0(n,i=0):
    return np.eye(2**n)[np.arange(2**n)^(1<<i)]
for k in (1,2,3):
    m=2*k+2
    h=H(list(range(m+1)))
    c=x0(m+1)
    for _ in range(k):c=step(h,c)
    a=2**m-1
    b=sum(1<<i for i in range(1,m,2))
    s=c[np.ix_([a,a+2**m],[b,b+2**m])]
    assert np.allclose(s,np.eye(2)*paths(k),rtol=0,atol=1e-14)
    print('k',k,'projected coefficient',paths(k))
h=H(list(range(-3,4)))
c=step(h,x0(7,3))
u=np.zeros_like(c)
for i in range(8):u[15*8+i,10*8+i]=paths(1)
p=[int(format(i,'07b')[::-1],2) for i in range(128)]
for r in range(6):
    norm=np.linalg.norm
    assert np.allclose(c,c[np.ix_(p,p)])
    assert 2*norm(c-u)>=norm(u-u[np.ix_(p,p)])>0
    c=step(h,c)
    u=step(h,u)
print('signed reflection checks passed')
