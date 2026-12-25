"""Exact Laurent arithmetic over the 1/(2n) grid for the two mover blocks."""
from collections import Counter
from itertools import product

def check(n,m):
    N = 2*n*m
    def norm(P):
        return {k:v%N for k,v in P.items() if v%N}
    def add(*a):
        r = Counter()
        for p in a:
            r.update(p)
        return norm(r)
    def mul(p,q):
        r = Counter()
        for (i,j),a in p.items():
            for (k,l),b in q.items():
                r[i+k,j+l] += a*b
        return norm(r)
    def bar(p):
        return norm({(-i,-j):v for (i,j),v in p.items()})
    def neg(p):
        return norm({k:-v for k,v in p.items()})
    def c(a):
        return norm({(0,0):a})
    t,s = {(1,0):1},{(0,1):1}
    x,y = add(t,c(-1)),add(s,c(-1))
    def C(a):
        return [[neg(y),c(-a),{}],[x,{},c(-a)],[{},x,y]]
    def dag(A):
        return [[bar(v) for v in r] for r in zip(*A)]
    def minus(A):
        return [[neg(v) for v in r] for r in A]
    def mm(A,B):
        return [[add(*(mul(p,q) for p,q in zip(a,b))) for b in zip(*B)] for a in A]
    def scale(A,v):
        return [[mul(p,c(v)) for p in a] for a in A]
    def ct(A):
        return A.get((0,0),0)
    E = [[{(k,0):1 for k in range(7)}],[{}],[{}]]
    U = [[{}],[{(0,k):1 for k in range(7)}],[{}]]
    W = [[{(-k,0):N-1 for k in range(1,8)}],[{}],[{}]]
    def theta(A):
        return sum(ct(mm(mm(dag(a),A),b)[0][0]) for a,b in [(E,U),(U,W),(W,E)])%N
    def plus(A,B):
        return [[add(i,j) for i,j in zip(a,b)] for a,b in zip(A,B)]
    def zero(A):
        assert not any(v for row in A for v in row)
    p = add(c(1),neg(bar(t)),s,mul(bar(t),s))
    base = [[add(t,neg(bar(t))),p,{}],[neg(bar(p)),add(s,neg(bar(s))),{}],[{},{},{}]]
    for h in range(N):
        if (2*n*h)%N==0 and (n*n*h)%N==0:
            A = scale(base,h)
            zero(plus(A,dag(A)))
            zero(mm(mm(dag(C(n)),A),C(n)))
            assert theta(A)==h
        if n*h%N==0 and m*h%N==0:
            A = scale([[{},bar(t),{}],[neg(bar(s)),{},{}],[{},{},{}]],h)
            zero(mm(mm(dag(C(n)),A),C(m)))
            assert theta(plus(A,minus(dag(A))))==h
    d = [[x,y,c(n)]]
    A = mm(dag(d),scale(d,N//2))
    assert theta(A)==N//2
    h = [[add(t,s)],[bar(t)],[c(3)]]
    B = mm(h,d)
    assert theta(plus(B,minus(dag(B))))==0
    print("orders",n,m,"diagonal, cross, residual and homotopy checks passed")

for n,m in [(2,2),(2,4),(3,6),(4,8),(5,7),(6,9)]:
    check(n,m)
