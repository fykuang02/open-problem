"""Finite exact tests for directions.md. Standard Python only."""
from itertools import combinations, product
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache

def check(cond):
    if not cond:
        raise AssertionError("counterexample")

def adj(p, q):
    return sum(abs(a-b) for a, b in zip(p, q, strict=True)) == 1

def edges(V):
    return [e for e in combinations(sorted(V), 2) if adj(*e)]

def fold():
    # Free induced two-dimensional mirror pair of complete stars.
    o, x = (0,0), (1,1)
    mirror = lambda p: (p[1]+1, p[0]-1)
    ctr = (o, x, mirror(o), mirror(x))
    V = sorted({(p[0]+i,p[1]+j) for p in ctr
                for i,j in product(range(-1,2), repeat=2) if abs(i)+abs(j)<=1})
    check(set(map(mirror,V))==set(V))
    E = edges(V)
    H = [z for z in V if z[0]-z[1]<1]
    d = defaultdict(int)
    left, right = 0,0
    for spins in product((-1,1),repeat=len(V)):
        s = dict(zip(V, spins, strict=True))
        # exp(2 beta) = 3, global exponential factor cancels
        w = 3 ** sum(s[u]==s[v] for u,v in E)
        a,b,c,e = [sum(s[p]*s[y] for y in V if adj(p,y)) for p in ctr]
        W = w*(a-c)*(b-e)
        left += 2*w*a*(b-e)
        right += W
        d[tuple(s[p]*s[mirror(p)] for p in H)] += W
    check(left==right and left>0 and min(d.values())>=0)
    print("fold:", 2**len(V), "spin assignments,", len(d), "overlap classes,",
          sum(v>0 for v in d.values()), "strictly positive classes")

def replica():
    V = tuple(product(range(2), range(3)))
    E = edges(V)
    L = list(combinations(V,2))
    @lru_cache(None)
    def partition(V0, ratio):
        Z = 0
        H = defaultdict(int)
        for bits in product((-1,1), repeat=len(V0)):
            s = dict(zip(V0,bits,strict=True))
            w = ratio ** sum(s[u]==s[v] for u,v in E if u in s and v in s)
            Z += w
            for u,v in product(V0, repeat=2):
                H[u,v] += w*s[u]*s[v]
        return Z, H
    # All pair-pair products, allowing coincident sites.
    table = defaultdict(int)
    for bits in product((-1,1), repeat=len(V)):
        s = dict(zip(V,bits,strict=True))
        w = 3 ** sum(s[u]==s[v] for u,v in E)
        for e,f in product(L, repeat=2):
            table[e,f] += w*s[e[0]]*s[e[1]]*s[f[0]]*s[f[1]]
    Z, pair = partition(V,3)
    D, num = 0, defaultdict(int)
    for bits in product((-1,1), repeat=len(V)):
        s = dict(zip(V,bits,strict=True))
        # Opposite-overlap edges always carry exactly one agreement.
        k = 3 ** sum(s[u]!=s[v] for u,v in E)
        zp, hp = partition(tuple(v for v in V if s[v]==1),9)
        zn, hn = partition(tuple(v for v in V if s[v]==-1),9)
        D += k*zp*zn
        oriented = {e:(u,v) if s[u]==1 else (v,u)
                    for e in L for u,v in (e,) if s[u]!=s[v]}
        for e,f in product(oriented,repeat=2):
            u,v = oriented[e]
            a,b = oriented[f]
            num[e,f] += 2*k*hp[u,a]*hn[v,b]
    check(D==Z**2)
    for e,f in product(L, repeat=2):
        check(F(num[e,f],D)==F(table[e,f],Z)-F(pair[e]*pair[f],Z**2))
        check(num[e,f]>=0)
    print("replica:", len(L)**2, "exact pair-pair identities")

def paths():
    V = tuple(product(range(-1,2), repeat=3))
    E = edges(V)
    nbr = {v:tuple(u for u in V if adj(v,u)) for v in V}
    boundary = [v for v in V if len(nbr[v])<6]
    def connect(s,t,avoid):
        if s in avoid or t in avoid:
            return
        seen = {s}
        queue = [(s,)]
        for p in queue:
            if p[-1]==t:
                return p
            for v in nbr[p[-1]]:
                if v not in seen and v not in avoid:
                    seen.add(v)
                    queue.append(p+(v,))
    def witness(e,p,q):
        for u,v in (e, e[::-1]):
            for s,t,i,j in ((u,v,p,q),(v,u,q,p)):
                path = connect(s,i,(t,j))
                if path:
                    second = connect(t,j,path)
                    if second:
                        return path,second
        raise AssertionError((e,p,q))
    n, worst = 0, 0
    for e in E:
        for p,q in combinations(boundary,2):
            A,B = witness(e,p,q)
            check(set(A).isdisjoint(B) and {A[0],B[0]}==set(e) and {A[-1],B[-1]}=={p,q})
            check(all(adj(u,v) for P in [A,B] for u,v in zip(P,P[1:])))
            n += 1
            worst = max(worst,len(A)+len(B))
    check(sum(6-len(nbr[v]) for v in V)==54)
    print("cube:", n, "disjoint path witnesses, maximum vertices used", worst)

if __name__ == "__main__":
    fold()
    replica()
    paths()
