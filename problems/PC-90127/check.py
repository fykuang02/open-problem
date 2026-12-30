"""Exact checks on a base of two vertices with seven parallel bonds."""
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
print("PASS")
