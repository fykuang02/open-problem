from fractions import Fraction as F
from itertools import combinations
from math import prod

# Triangle plus a long ear. Different slopes on many arcs.
n = 7
edges = [(0,1),(1,2),(2,0),(1,3),(3,4),(4,5),(5,6),(6,2),(3,5)]
arcs = edges + [(v,u) for u,v in edges]
d = {(u,v):(3*u+v*v+u*v*v)%11 for u,v in arcs}
assert sum(d[u,v]-d[v,u] for u,v in edges[:3])
w = {e:F(1)+F(int(e==(0,1)),1000) for e in arcs}
def oriented(tree,r):
    seen = {r}
    a = []
    while len(seen) < n:
        for u,v in tree:
            if (u in seen) != (v in seen):
                if u in seen:
                    u,v = v,u
                a.append((u,v))
                seen.add(u)
                break
        else:
            return None
    return a
trees = [t for t in combinations(edges,n-1) if oriented(t,0)]
g = [[sum(d[e] for e in oriented(t,r)) for r in range(n)] for t in trees]
wp = [[prod(w[e] for e in oriented(t,r)) for r in range(n)] for t in trees]
mean = [sum(a[r]*b[r] for a,b in zip(g,wp))/sum(b[r] for b in wp) for r in range(n)]
z = [[F(v-a[0]) for v in a[1:]] for a in g]
m = len(trees)
I = range(n-1)
mu = [sum(a[i] for a in z)/m for i in I]
y = [a-mean[0] for a in mean[1:]]
t = [[a[i]-mu[i] for i in I] for a in z]
A = [[sum(a[i]*a[j] for a in t)/m for j in I]+[y[i]-mu[i]] for i in I]
for i in I:
    assert A[i][i] > 0
    A[i] = [x/A[i][i] for x in A[i]]
    for j in I:
        if i != j:
            A[j] = [x-A[j][i]*v for x,v in zip(A[j],A[i])]
q = [(1+sum(a[i]*A[i][-1] for i in I))/m for a in t]
assert min(q)>0 and sum(q)==1 and y!=mu
assert all(sum(c*a[i] for c,a in zip(q,z))==y[i] for i in I)
print('trees',m,'rank',n-1,'all root differences exact, min weight %.9f'%min(q))
