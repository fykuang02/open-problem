"""Exact integer optimization and a separate continuous star calculation."""
from functools import lru_cache
from random import Random
from math import exp, expm1
rng = Random(270422)
l = 4
n = l*l
allv = (1 << n)-1
adj = [[j for j in range(n) if sum(min((x-y)%l,(y-x)%l)
       for x,y in zip(divmod(i,l),divmod(j,l))) == 1] for i in range(n)]
edges = [(i,j) for i in range(n) for j in adj[i] if i < j]
def edge(i,j):
    return min(i,j),max(i,j)


def enumerate_all(mask):
    if not mask:
        yield ()
        return
    bit = mask & -mask
    i = bit.bit_length()-1
    for rest in enumerate_all(mask ^ bit):
        yield ((i,i),)+rest
    for j in adj[i]:
        if mask >> j & 1:
            for rest in enumerate_all(mask ^ bit ^ (1 << j)):
                yield (edge(i,j),)+rest


def labels(conf):
    lab = [-1]*n
    for x,y in conf:
        lab[x],lab[y] = y,x
    assert min(lab) >= 0
    return lab


tested = longest = 0
for sample in range(120):
    weights = {e:rng.randrange(-10**11,10**11) for e in edges+[(i,i) for i in range(n)]}

    @lru_cache(None)
    def solve(mask,i):
        if not mask:
            return 0,()
        x = (mask & -mask).bit_length()-1
        best = (10**19,())
        for y in [x]+adj[x]:
            if mask >> y & 1 and (x or (x==y)==i):
                val,rest = solve(mask & ~(1 << x) & ~(1 << y),i)
                e = edge(x,y)
                best = min(best,(weights[e]+val,(e,)+rest))
        return best

    a,b = [solve(allv,i) for i in (0,1)]
    if sample == 0:
        brute = [(10**19,())]*2
        count = 0
        for c in enumerate_all(allv):
            i = int(c[0]==(0,0))
            brute[i] = min(brute[i],(sum(weights[e] for e in c),c))
            count += 1
        assert brute == [a,b]
        print('4x4 torus independent enumeration', count, 'coverings')
    L,R = labels(a[1]),labels(b[1])
    assert sum((L[x]==x)!=(R[x]==x) for x in range(1,n)) == 1
    size = len(set(a[1]) ^ set(b[1]))
    assert size == sum(x!=y for x,y in zip(L,R))+1
    longest = max(longest,size)
    for v in range(1,n):
        if v in adj[0] or set(adj[v]) & set(adj[0]):
            continue
        for i in (0,1):
            mask = allv ^ (1 << v)
            base = solve(mask,i)[0]
            choices = [(weights[v,v],v)]
            for w in adj[v]:
                off = solve(mask ^ (1 << w),i)[0]-base
                assert -weights[w,w] <= off <= max([-weights[w,w]] +
                    [weights[u,u]-weights[edge(u,w)] for u in adj[w] if u!=v])
                choices.append((weights[edge(v,w)]+off,w))
            val,label = min(choices)
            assert base+val == (a,b)[i][0] and label == (L,R)[i][v]
            tested += 1
print('star identities',tested,'endpoint checks',sample+1,'largest observed size',longest)

# Exp(1) independent candidates. One dimer has offset shifted upward by s.
# Given its cost x, exactly the lowest of the remaining D independent entries
# must lie between x and x+s. By symmetry 1/D of these are monomers.
D = 4
for s in (1.,.01,1.e-5):
    changed = -expm1(-D*s)/(D+1)
    M = 40000
    integral = sum(exp(-(D+1)*(i+.5)*20/M)*(-expm1(-D*s))/D for i in range(M))*20/M
    assert abs(changed/D-integral) < 1.e-6*changed/D
    print('offset',s,'change',format(changed,'.8g'),'endpoint/change',round(integral/changed,6))

# Section 5. Independently test the two deterministic metric inequalities.
from heapq import heappush, heappop
vertices = [(x,y) for x in range(7) for y in range(7)]
def dist(u,v):
    return abs(u[0]-v[0])+abs(u[1]-v[1])
graph = {v:[u for u in vertices if dist(u,v)==1] for v in vertices}
origin = (0,0)
def distances(ones):
    costs = {v:100 for v in vertices}
    costs[origin] = 0
    todo = [(0,origin)]
    while todo:
        weight,v = heappop(todo)
        if costs[v] != weight:
            continue
        for u in graph[v]:
            z = weight + int(u in ones)
            if z < costs[u]:
                costs[u] = z
                heappush(todo,(z,u))
    return costs

walk = [(x,6-y if x % 2 else y) for x,y in vertices]
theta = 0.11
max_gap = max_level = 0
for trial in range(60):
    ones = {u for u in vertices if dist(u,origin) >= 3 and rng.random() < 0.7}
    costs = distances(ones)
    for v in vertices:
        near = {w for w in vertices if dist(v,w)<=2}
        gap = costs[v]-distances(ones-near)[v]
        assert 0 <= gap <= len(near) <= 1+4**2
        max_gap = max(gap,max_gap)
    total = level = 0
    for v in walk:
        level = max(level,costs[v])
        total += (v in ones)*exp(theta*costs[v])
        assert total + 1.e-12 >= expm1(theta*level)/(-expm1(-theta))
    max_level = max(max_level,level)
assert max_gap > 0 and max_level > 1
print('weighted metric checks',60*len(vertices),'max gap',max_gap,'max level',max_level)
