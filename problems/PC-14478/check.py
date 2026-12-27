"""Check the four-variable construction and the signs in the Gram expansion."""
from itertools import combinations, product
import numpy as np

cases = [
    ((0,0,0,0),1,5,(2,2,2,2)), ((2,0,0,0),1,3,(2,1,1,1)),
    ((2,2,0,0),1,2,(1,1,1,1)), ((2,2,2,0),1,2,(1,1,1,2)),
    ((2,2,2,2),1,3,(2,2,2,2)), ((1,1,1,0),2,4,(2,2,2,1)),
    ((1,1,1,2),2,3,(2,2,2,1)), ((1,1,1,1),2,2,(1,1,1,1))]
for ts, s, d, m in cases:
    # Twice the atom and t values, all arithmetic integral.
    a = {15:-2}
    for i in range(4):
        a[15-(1<<i)] = ts[i]
    for i,j in combinations(range(4),2):
        a[15-(1<<i)-(1<<j)] = max(0,2-ts[i]-ts[j])
    for x in range(1,16):
        doubled = sum(v for t,v in a.items() if x&t)
        count = sum(m[i] for i in range(4) if x & (1<<i))
        if ts == (2,2,0,0) and x&12 == 12:
            count -= 1
        assert s*doubled == 2*min(d,count)
print("verified 8 vertex types x 15 coordinates")

def atoms(h):
    ans = np.zeros(16)
    for t in range(1,16):
        for r in range(16):
            if r&t == r:
                ans[t] -= (-1)**(bin(t^r).count('1')) * h[15^r]
    return ans

def edge(i,j,b):
    a = np.eye(3)
    a[i,j] = a[j,i] = -b
    return a

def grams(local, p):
    for a in local:
        assert np.min(np.linalg.eigvalsh(a)) > -1.e-13
    g = []
    for x in range(16):
        a = np.sqrt(np.outer(p,p))
        for i in range(4):
            if x & (1<<i):
                a *= local[i]
        g.append(a)
    return g

def entropy(g):
    s = np.linalg.eigvalsh(g)
    s = s[s > 1e-14]
    return -s @ np.log(s)

g = grams([edge(i,j,.999) for i,j in combinations(range(3),2)]
          + [np.eye(3)], np.ones(3)/3)
a = atoms([entropy(x) for x in g])
assert a[15] < -.2 and min(a[1:15]) >= -1e-12
print("forest full atom %.7f nats" % a[15])

p = np.array([.2,.3,.5])
local = [1.5*np.eye(3)-.5, edge(0,1,.6), edge(1,2,.7), edge(2,0,.8)]
g = grams(local, p)
a = atoms([entropy(x) for x in g])
assert min(a[1:15]) >= -1e-12
# Compare the finite walk sum up to k=7 to the matrix-power formula.
f = np.zeros(16)
b = np.zeros(16)
for k in range(2,8):
    for x in range(1,16):
        f[x] += (np.trace(np.linalg.matrix_power(np.eye(3)-g[x], k))
                 -sum((1-p)**k))/(k*(k-1))
    for w in product(range(3), repeat=k):
        if len(set(w)) == 1:
            continue
        c = 1/(k*(k-1))
        z = np.ones(4)
        for i,j in zip(w, w[1:]+w[:1]):
            if i == j:
                c *= 1-p[i]
            else:
                c *= np.sqrt(p[i]*p[j])
                z *= np.array([-a[i,j] for a in local])
        for t in range(1,15):
            val = c
            for i in range(4):
                val *= (1-z[i]) if t & (1<<i) else z[i]
            b[t] += val
assert np.max(abs(atoms(-f)[1:15]-b[1:15])) < 1e-12
print("trine, lengths 2..7, proper atom discrepancy < 1e-12")
