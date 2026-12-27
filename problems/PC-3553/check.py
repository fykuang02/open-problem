"""Projection kernel and ground-region checks for the two bounds."""
from itertools import product
from math import erfc, sqrt
from random import Random
import numpy as np

# Restrict half-line means to bins 0,...,m-1 with zero outside.
for h in (.5, .25, .125, .0625):
    m = int(6/h)
    w = np.array([(erfc(i*h/sqrt(2))-erfc((i+1)*h/sqrt(2)))/2 for i in range(m+1)])
    G = np.zeros((m,m))
    G[0,0] += w[0]/2  # central pair contribution after odd normalization
    for j in range(1,m+1):
        v = np.zeros(m)
        v[j-1] = -1
        if j<m:
            v[j] = 1
        G += .5*w[j]*w[j-1]/(w[j]+w[j-1])*np.outer(v,v)
    gap = np.linalg.eigvalsh(G/np.sqrt(np.outer(w[:-1],w[:-1])))[0]
    print("bin width",h,"odd-bin energy gap / h^2 %.7f"%(gap/h**2))
    assert 0.05 < gap/h**2 < 0.5

rng = Random(3553)
E = [(i,j) for i in range(9) for j in range(i+1,9)
     if j-i==3 or (j-i==1 and i//3==j//3)]
for pinned in (0,3):
    S = np.array(sorted({tuple(s[i]*s[j] for i,j in E)
                         for tail in product((-1,1),repeat=9-pinned)
                         for s in [(1,)*pinned+tail]}))
    for _ in range(100):
        J = np.array([rng.gauss(0,1) for e in E])
        s = S[np.argmax(S@J)]
        n = np.sum(S!=s,axis=1)
        a = rng.uniform(0,.4)
        gaps = (s-S)@J
        assert np.allclose((s-S)@(J+a*s),gaps+2*a*n)
        assert bool(np.all(gaps>=2*a*n)) == bool(np.all((s-S)@(J-a*s)>=0))
    print("fixed vertices",pinned,"translated identities tested over",len(S),"bond vectors")
