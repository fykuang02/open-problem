"""Gauge orbits, copy process and projected gap for S3 -> Z2, three links."""
from itertools import permutations, product
from collections import Counter
import numpy as np

G = list(permutations(range(3)))
L = 3
def mul(a,b):
    return tuple(a[x] for x in b)
def inv(a):
    return tuple(a.index(i) for i in range(3))
def parity(a):
    return sum(a[i]>a[j] for i in range(3) for j in range(i+1,3))%2
def gauge(x,i,h):
    g,b = map(list,x)
    g[i-1] = mul(g[i-1],inv(h))
    g[i] = mul(h,g[i])
    b[i] ^= parity(h)
    return tuple(g),tuple(b)
def copy(x,i,left):
    g,b = x
    b = list(b)
    b[i+left] = b[i+1-left]^parity(g[i])
    return g,tuple(b)
def hol(x):
    g,b = x
    return mul(mul(g[0],g[1]),g[2])
def chi(x):
    h = hol(x)
    return sum(h[i]==i for i in range(3))-1
def flat(x):
    g,b = x
    return all(b[i]^b[i+1]==parity(g[i]) for i in range(L-1))
orbits = {}
reps = []
for x in product(product(G,repeat=L),product(range(2),repeat=L)):
    if x in orbits:
        continue
    reps.append(x)
    for hs in product(G,repeat=L):
        y = x
        for i,h in enumerate(hs):
            y = gauge(y,i,h)
        assert flat(x)==flat(y) and chi(x)==chi(y)
        if y in orbits:
            assert orbits[y]==len(reps)-1
        orbits[y]=len(reps)-1
assert len(orbits)==12**L
print("orbits",len(reps),"stationary sizes",
      sorted(Counter(orbits.values())[i] for i,r in enumerate(reps) if flat(r)))
for p,q in [(1,1),(4,1)]:
    M = np.zeros((len(reps),len(reps)))
    for x,i in orbits.items():
        row = np.zeros(len(reps))
        for j in range(L-1):
            for a,w in [(1,p),(0,q)]:
                row[orbits[copy(x,j,a)]] += w
                row[i] -= w
        if x==reps[i]:
            M[i] = row
        else:
            assert (M[i]==row).all()
    ev = np.linalg.eigvals(-M)
    assert np.max(np.abs(ev.imag))<1.e-8
    nz = sorted(x.real for x in ev if x.real>1.e-7)
    assert len(ev)-len(nz)==4
    expected = p+q-2*np.sqrt(p*q)*np.cos(np.pi/L)
    assert abs(nz[0]-expected)<1.e-8
    print("p q",p,q,"zero modes",4,"projected gap %.5f" % nz[0])
