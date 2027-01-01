"""Check the conditional comparison for all partitions of short paths."""
from fractions import Fraction as Q
from itertools import combinations

def partitions(t):
    if not t:
        yield ()
    else:
        for pi in partitions(t-1):
            for k in range(max(pi, default=-1)+2):
                yield pi+(k,)

def rank(pi, mask):
    v = list(pi)
    for j in range(len(v)-1):
        if mask >> j & 1:
            x, y = v[j:j+2]
            v = [x if a == y else a for a in v]
    return len(set(v))

for p in (Q(1,4), Q(2,5), Q(2,3)):
    a = p/(p+3*(1-p))
    b = a*(1-p)
    for r in range(1, 6):
        obs = {}
        for pi in partitions(r+1):
            weights = [(p/(1-p))**bin(A).count("1") * 3**rank(pi, A)
                       for A in range(2**r)]
            Z = sum(weights)
            mu = sum(bin(A).count("1")*v for A,v in enumerate(weights))/Z
            obs[pi] = weights[-1]/Z, mu
        count = 0
        for u, (f, h) in obs.items():
            for v, (g, k) in obs.items():
                if u == v or any(u[i]==u[j] and v[i]!=v[j]
                                for i,j in combinations(range(r+1),2)):
                    continue
                count += 1
                assert k-h >= g-f >= Q(2,3)*b**r
        print("p",p,"edges",r,"strict coarsenings",count,"passed")
