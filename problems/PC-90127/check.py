"""Matching, tree-phase and signed-field checks for PC-90127."""
from fractions import Fraction as Q

degree = 7
q = Q(1,2)  # tanh J
# Positive tangent addition up to the first crossing of pi/2.
def add(a,b):
    if a is None or b is None or a*b >= 1:
        return None
    return (a+b)/(1-a*b)

def star(x, extra_leaf):
    a = x
    for i in range(degree):
        y = add(x,q*x) if extra_leaf and i==0 else x
        a = add(a,None if y is None else q*y)
    return a

for j in range(1,1000):
    x = Q(j,1000)
    if star(x,True) is None and star(x,False) is not None:
        # Base partition function is proportional to cos(2t)+exp(-2dJ).
        assert (1-x*x)/(1+x*x)+((1-q)/(1+q))**degree>0
        print("tan t(P+leaf) <= ",x," < tan t(P), tan t(base)",sep="")
        break
else:
    raise AssertionError

# Complete the depth-R labelled nonbacktracking tree to a finite lift.
for R in range(1,5):
    nodes = {(): (0,0)}
    count = [1,0]
    partial = [dict() for _ in range(degree)]
    frontier = [()]
    for depth in range(R):
        new = []
        for path in frontier:
            side,a = nodes[path]
            for edge in range(degree):
                if path and path[-1]==edge:
                    continue
                child = path+(edge,)
                b = count[1-side]
                count[1-side] += 1
                nodes[child] = (1-side,b)
                new.append(child)
                u,v = (b,a) if side else (a,b)
                assert u not in partial[edge]
                partial[edge][u] = v
        frontier = new
    def components(M, n):
        adj=[[] for _ in range(2*n)]
        for matching in M:
            for a,b in matching.items():
                adj[a].append(n+b)
                adj[n+b].append(a)
        used=set()
        for x in range(2*n):
            if x in used:continue
            todo=[x]
            block={x}
            while todo:
                for v in adj[todo.pop()]:
                    if v not in block:
                        block.add(v)
                        todo.append(v)
            used.update(block)
            yield block
    for extra in (0,1,3):
        m=max(count)
        sheets=m+extra
        labels=set(range(m))
        M=[a.copy() for a in partial]
        for matching in M:
            assert len(set(matching.values()))==len(matching)
            matching.update(zip(sorted(labels-set(matching)),sorted(labels-set(matching.values()))))
            matching.update((v,v) for v in range(m,sheets))
        blocks=list(components(M,sheets))
        assert len(blocks)==1+extra
        while len(blocks)>1:
            j,a=next((j,a) for j in range(2) for a in sorted(blocks[0])
                     if a<sheets and a not in partial[j])
            c=min(blocks[1])
            M[j][a],M[j][c]=M[j][c],M[j][a]
            new=list(components(M,sheets))
            assert len(new)==len(blocks)-1
            blocks=new
        for j in range(degree):
            assert set(M[j])==set(M[j].values())==set(range(sheets))
            assert all(M[j][a]==b for a,b in partial[j].items())
        assert len(set(nodes.values()))==len(nodes)
        print("R",R,"nodes",len(nodes),"sheets",sheets,"merges",extra)
from itertools import product
from cmath import exp
from math import atan,tanh,tan,cos,pi
E=[(0,1,0.5),(1,2,0.3),(2,0,0.8)]
def signed(i,S,y):
    l=u=y[i]
    for a,b,J in E:
        if i not in (a,b):continue
        j=a+b-i
        if j not in S:continue
        L,U=signed(j,S-{i},y)
        l+=min(0,atan(tanh(J)*tan(L)))
        u+=max(0,atan(tanh(J)*tan(U)))
    assert -pi/2<l<=u<pi/2
    return l,u
def Z(h,y):
    return sum(exp(sum((h[i]+1j*y[i])*s[i] for i in range(3))+
                   sum(J*s[a]*s[b] for a,b,J in E)) for s in product([-1,1],repeat=3))
num=0
for y in product((-0.45,0.15,0.4),repeat=3):
    bound=1.
    for i in range(3):
        l,u=signed(i,set(range(i,3)),y)
        bound*=cos(max(abs(l),abs(u)))
    for h in product((-1,0,0.3),repeat=3):
        assert abs(Z(h,y))>=bound*Z(h,[0]*3).real-1e-12
        num+=1
print('signed triangle checks:',num)

# Strict tree-phase separation by sibling leaf transfer on complete graphs.
from collections import Counter, defaultdict
from itertools import combinations, permutations
from math import factorial

def witness(n):
    labels = tuple(range(1,n))
    P = {(0,)+s for k in range(n) for s in permutations(labels,k)}
    D = set(P)
    M = sum(factorial(n-2)//factorial(k) for k in range(n-1))
    h = (M-1)//n
    m = M-h
    assert n*m >= len(P) > n*(m-1) and m < M
    want = {c:h for c in labels}
    seen = set()
    for j,k in combinations(labels,2):
        available = [i for i in labels if i not in (j,k)]
        for ix,order in enumerate(permutations(available)):
            p = (0,)+order
            if n == 4:
                b,c = (j,k) if k==j%3+1 else (k,j)
            else:
                b,c = (j,k) if ix < factorial(n-3)//2 else (k,j)
            if not want[c]:
                continue
            assert p not in seen and p+(c,b) in D and p+(c,0) not in D
            seen.add(p)
            D.remove(p+(b,c))
            D.add(p+(c,0))
            want[c] -= 1
    assert not any(want.values())
    assert len(seen)==(n-1)*h and len(P)==len(D)
    mult = Counter(p[-1] for p in D)
    assert all(mult[i]==m for i in labels) and mult[0]==1+(n-1)*h<=m

    # Test the immersion, construct each matching and check connectivity.
    nxt = Counter()
    idx = {}
    for p in sorted(D):
        idx[p] = nxt[p[-1]]
        nxt[p[-1]] += 1
    assigned = defaultdict(dict)
    for p in D:
        if len(p)==1:
            continue
        a,b = p[-2:]
        i,j = idx[p[:-1]],idx[p]
        if b<a:
            a,b,i,j = b,a,j,i
        assert i not in assigned[a,b]
        assigned[a,b][i]=j
    adj=defaultdict(list)
    for a,b in combinations(range(n),2):
        pairs=assigned[a,b]
        assert len(pairs)==len(set(pairs.values()))
        free=set(range(m))
        pairs.update(zip(sorted(free-set(pairs)),sorted(free-set(pairs.values()))))
        assert set(pairs)==set(pairs.values())==free
        for i,j in pairs.items():
            adj[a,i].append((b,j))
            adj[b,j].append((a,i))
    reached={(0,0)}
    todo=list(reached)
    while todo:
        u=todo.pop()
        for v in adj[u]:
            if v not in reached:
                reached.add(v)
                todo.append(v)
    assert len(reached)==n*m
    print("K",n,"nodes",len(D),"old sheets",M,"new",m,"transfers",len(seen))
    return P,D

def crossed(T,x,root_q):
    # x = tan(field). Use exact addition until a message exits.
    accum = {p:x for p in T}
    for p in sorted(T,key=len,reverse=True):
        if len(p)==1:
            break
        transmission = root_q if 0 in p[-2:] else Q(1,2)
        accum[p[:-1]] = add(accum[p[:-1]],transmission*accum[p])
        if accum[p[:-1]] is None:
            return True
    return False

for n in range(4,9):
    P,D = witness(n)
    if n==4:
        for rq in [Q(1,2),Q(3,5)]:
            lo,hi=Q(0),Q(1)
            assert crossed(D,hi,rq)
            for _ in range(32):
                x=(lo+hi)/2
                if crossed(D,x,rq):
                    hi=x
                else:
                    lo=x
            assert crossed(D,hi,rq) and not crossed(P,hi,rq)
            print("K4 root transmission",rq,"tan t(D) <=",hi,"< tan t(P)")

# Count labelled lifts where the prescribed rooted star occurs, first
# unrestricted and then connected, using three parallel bonds.
from math import comb
connected={}
for m in range(1,5):
    perms=list(permutations(range(m)))
    count=connected_count=0
    for p in product(perms,repeat=3):
        if len({e[0] for e in p})<3:
            continue
        count+=1
        if len(list(components([dict(enumerate(e)) for e in p],m)))==1:
            connected_count+=1
    pred = m*(m-1)*(m-2)*factorial(m-1)**3
    assert pred==count
    connected[m]=pred-sum(comb(m-1,r-1)*comb(m,r)*connected[r]*factorial(m-r)**3 for r in range(1,m))
    assert connected[m]==connected_count
    print("star sheets",m,"all",count,"connected",connected_count)
print("PASS")
