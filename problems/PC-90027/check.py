"""Python 3 + NumPy. Integer contraction of the turn-weighted contour automaton."""
import numpy as np
from fractions import Fraction as F

# Grow the trie, using 0 for I and 1 for O.
limit = 40
special = {'000':None, '111':None, '11':2, '00':2, '11011':-4, '001100':-2}
def words(s='', z=0j, vel=1+0j, visited=frozenset([0j])):
    for b in '01':
        if s.endswith(b*2):
            continue
        v=vel*((1j if b=='1' else -1j) if s.endswith(b) else 1)
        y=z+v
        if y in visited:
            continue
        r=abs(y.real)+abs(y.imag)
        t=s+b
        if len(t)+r>limit:
            continue
        if len(t)>1 and r==1:
            yield t
        else:
            yield from words(t,y,v,visited|{y})

# Use array storage and suffix links. Build prefixes on demand.
from array import array
nxt=[array('i',[0]),array('i',[0])]
bad=bytearray([0])
beta=array('b',[0])
def insert(s,w):
    i=0
    for b in s:
        a=nxt[int(b)]
        if not a[i]:
            a[i]=len(bad)
            for row in nxt: row.append(0)
            bad.append(0)
            beta.append(0)
        i=a[i]
    if w is None: bad[i]=1
    else: beta[i]+=w
for s in words(): insert(s,None)
for s,w in special.items(): insert(s,w)
N=len(bad)
fail=array('i',[0])*N
queue=array('i',[row[0] for row in nxt])
for i in queue:
    f=fail[i]
    bad[i]|=bad[f]
    beta[i]+=beta[f]
    for row in nxt:
        if row[i]:
            fail[row[i]]=row[f]
            queue.append(row[i])
        else: row[i]=row[f]

D=10**7
activity=F(4749,1000)
p=activity/(1+activity)
def weight(b):
    fourth=p**b/(1+activity)
    w=int(D*float(fourth)**0.25)+1
    assert (w-1)**4<=D**4*fourth<=w**4
    return w
from functools import lru_cache
weight=lru_cache(None)(weight)
W=np.array([0 if hit else weight(b) for b,hit in zip(beta,bad)],dtype=np.int64)
U,V=(np.asarray(row) for row in nxt)
A,B=W[U],W[V]
print('states',N,'activity',activity,flush=True)
x=np.full(N,10**9,dtype=np.int64)
for step in range(100):
    assert x.min()>=1 and x.max()<=10**11 and W.max()<=2*D
    raw=A*x[U]+B*x[V]
    y=1+raw//D
    if np.all(y<=x):
        print('comparison',step+1,'minimum slack',min(D*x-raw))
        break
    x=y
else: raise AssertionError('did not contract')
