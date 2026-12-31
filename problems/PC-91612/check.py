"""Check the sector split on small grids and the bridge factor on all small sets."""
from itertools import product
from functools import cache

def edges(S):
    return [(v, w) for v in S for w in S if v < w and
            sum(abs(x-y) for x, y in zip(v,w)) == 1]

@cache
def c(S):
    # Sum over connected spanning subgraphs by subtracting proper
    # components containing the first vertex.
    if len(S) == 1:
        return 1
    first = min(S)
    rest = sorted(S - {first})
    return int(not edges(S)) - sum(
        c(A) for mask in range(2**len(rest)-1)
        if not edges(S - (A := frozenset([first]+[v for j,v in enumerate(rest)
                                                 if mask >> j & 1]))))

def sector(m,n,q,same):
    grid = frozenset(product(range(m),range(n)))
    @cache
    def count(S):
        if not S:
            return 1
        first = min(S)
        rest = list(S - {first})
        total = 0
        for mask in range(2**len(rest)):
            A = frozenset([first] + [v for j,v in enumerate(rest) if mask >> j & 1])
            left, right = (any(x==a for x,y in A) for a in (0,m-1))
            total += c(A)*(q-left-right+int(same and left and right))*count(S-A)
        return total
    expected = 0
    for colors in product(range(q),repeat=len(grid)):
        f = dict(zip(grid,colors))
        expected += (all(f[v]!=f[w] for v,w in edges(grid)) and
                     all((x!=0 or f[x,y]!=0) and (x!=m-1 or f[x,y]!=1-same)
                         for x,y in grid))
    assert count(grid) == expected
    return expected

for m,n in [(2,2),(3,2),(4,2)]:
    eq, diff = [sector(m,n,4,b) for b in (True,False)]
    print("m,n,equal,different,full",m,n,eq,diff,4*(eq+3*diff))
grid = list(product(range(5), range(2)))
hits = 0
for mask in range(1<<len(grid)):
    S = frozenset(v for j,v in enumerate(grid) if mask>>j & 1)
    if len({x for x,y in S}) < 5:
        continue
    for i in range(4):
        a,b = ([y for x,y in S if x==k] for k in (i,i+1))
        if len(a)==len(b)==1:
            L = frozenset(v for v in S if v[0]<=i)
            assert c(S) == -(a==b)*c(L)*c(S-L)
            hits += 1
print("root bridge tests", hits)
