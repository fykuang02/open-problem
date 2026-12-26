"""Marker expectation, insertion loop bound, and a finite-size diagnostic."""
from itertools import product
from math import pi,cos
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

q=6
def loop(word):
    path=list(word)
    parity=path[0]%2
    trace=[]
    def move(i):
        assert (path[i]-path[i+1])%2
        trace.append((i,(path[i]-path[i+1])%q not in (1,q-1)))
        path[i],path[i+1]=path[i+1],path[i]
    for i in range(2,len(path)-1):
        pos=i
        while pos>1 and path[pos]%2!=parity and path[pos-1]%2==parity:
            move(pos-1)
            pos-=1
    left=0
    right=len(path)-1
    while left+1<right:
        if path[left+1]%2!=parity:
            move(left)
            left+=1
        else:
            move(right-1)
            right-=1
    assert (path[left],path[right])==(word[0],word[-1])
    move(left)
    assert trace[-1][1]
    for i,flag in trace[::-1]:
        move(i)
    assert tuple(path)==word
    return len(trace)

for d in range(1,11):
    length=max(loop((0,)+w+(3,)) for w in product((0,1),repeat=d-1))
    assert length<=d*(d+1)
    print('path',d,'max moves',length)

def op(words,edges,ring,full=False,hops=False):
    lookup={w:i for i,w in enumerate(words)}
    row=[]
    col=[]
    for k,w in enumerate(words):
        if hops:
            for x in edges:
                for sign in (-1,1):
                    z=list(w)
                    z[x]=(z[x]+sign)%ring
                    row.append(lookup[tuple(z)])
                    col.append(k)
        else:
            for x,y in edges:
                dist=(w[x]-w[y])%ring
                if (dist%2 if full else dist in (1,ring-1)):
                    z=list(w)
                    z[x],z[y]=z[y],z[x]
                    row.append(lookup[tuple(z)])
                    col.append(k)
    return coo_matrix((np.ones(len(row)),(row,col)),shape=(len(words),)*2).tocsr()
def top(M):
    E,V=eigsh(M,1,which='LA',v0=np.ones(M.shape[0]),tol=1.e-13,maxiter=6000)
    assert np.linalg.norm(M@V[:,0]-E[0]*V[:,0])<1.e-9
    return E[0],V[:,0]

sites=list(range(4))
edges=[(0,1),(0,2),(1,3),(2,3)]
words=list(product(range(q),repeat=4))
P=op(words,edges,q)
F=op(words,edges,q,full=True)
T=op(words,sites,q,hops=True)
E,_=top(P)
assert abs(E-top(F)[0])<1.e-10
assert abs(E-top(op(list(product(range(2),repeat=4)),edges,2))[0])<1.e-10
print('plaquette parity optimum',round(E,8))
for j in (.4,.1,.02):
    e,v=top(P+j*T)
    bad=sum(z*z for z,w in zip(v,words) if (w[0]-w[3])%q==3)
    assert 0<=v@((F-P)@v)<8*j
    assert e>=E-1.e-11
    print('plaquette hopping',j,'incompatible diagonal probability',round(bad,8))

n=8
bonds=[(i,(i+1)%n) for i in range(n)]
base=[w for w in product(range(2),repeat=n) if sum(w)==n//2]
K=op(base,bonds,2)
E,psi=top(K)
lift=[w for w in product((0,1,5),repeat=n) if w.count(1)==n//2-1 and w.count(5)==1]
A=op(lift,bonds,q)
for m in (0,1,2,3,4):
    k=2*pi*m/n
    vec=np.array([psi[base.index(tuple(1 if a==5 else a for a in w))]
                  *np.exp(1j*k*w.index(5)) for w in lift])/np.sqrt(n//2)
    assert abs(np.vdot(vec,vec)-1)<1.e-12
    shift=E-np.vdot(vec,A@vec).real
    assert abs(shift-E*(1-cos(k))/(n//2))<1.e-11
    print('marker Fourier index',m,'energy shift',round(abs(shift),8))
