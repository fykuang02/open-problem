"""Check the cost margin even when the two required anchors face incorrectly."""
from itertools import product

def verify(values, H):
    k = len(values)
    left, right = (0,0), (k+2,0)
    choices = lambda p: [(p[0]+a,p[1]+b) for a,b in ((0,1),(1,0),(0,-1),(-1,0))
                         if -1 <= p[0]+a <= k+3 and -1 <= p[1]+b <= 1]
    count = 0
    for a,b in product([0,1], [k+1,k+2]):
        start, end = (1-a,0), (2*k+3-b,0)
        def walk(path, total):
            nonlocal count
            p = path[-1]
            if p == end:
                count += 1
                if len(path)-1 == k:
                    assert a == 0 and b == k+2
                    assert total == sum(values)
                else:
                    assert total >= sum(values)+H
                return
            if len(path)-1 == k+4:
                return
            for q in choices(p):
                if q in path or q in [(a,0),(b,0)]:
                    continue
                i = min(q[0], p[0])
                w = values[i-1] if p[1] == q[1] == 0 and 1 <= i <= k else H
                walk(path+[q], total+w)
        walk([start], 0)
    return count

H = 3
for k in range(1,5):
    cases = sum(verify(v,H) for v in product(range(1,H+1), repeat=k))
    assert cases > H**k
    print(f"length {k}, anchored paths and weight choices checked {cases}")

# Enumerate all simple unit connections between the two exterior anchors.
for K in range(4, 13):
    road = {}
    def edge(p,q):
        road.setdefault(p,set()).add(q)
        road.setdefault(q,set()).add(p)
    edge((-1,0),(0,0))
    edge((K,0),(K+1,0))
    for x in (0,K-1):
        for i in (0,1):
            edge((x,i),(x+1,i))
            edge((x+i,0),(x+i,1))
    for x in range(1,K-1):
        edge((x,1),(x+1,1))
    assert sum(map(len, road.values()))//2 == K+2+6
    def paths(path):
        v = path[-1]
        if v == (K+1,0):
            yield path
        else:
            for w in road[v]:
                if w not in path:
                    yield from paths(path+[w])
    routes = list(paths([(-1,0)]))
    assert len(routes)==4
    for route in routes:
        assert len(route)-1 == K+4
        for x in (0,K-1):
            assert sum(x <= a <= x+1 for a,b in route)==3
print('two-square bypass verified for K = 4 through 12')
