"""Exact finite Fourier tests of (1)-(2), with a regularized multiplier."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement

# Positive even multiplier on Z/7. This tests algebra, not the IR cutoff.
N = 7
def g(k):
    return F(1,1+min(k%N,(-k)%N)**2)
def avg(fun):
    return sum(fun(p) for p in range(N))/N
def h(k):
    return avg(lambda p:g(p)*g(p+k))
def triple(k):
    return avg(lambda p:g(k+p)*h(p))
a,b=avg(g),triple(0)
assert triple(1)!=b

def minus(t,i):
    return t[:i]+t[i+1:]
def A(f,t):
    return (len(t)+1)*avg(lambda u:f(tuple(sorted(t+(u,)))))
def C(f,t):
    return sum((f(minus(t,i)) for i in range(len(t))),F(0))/max(len(t),1)
def G(t):
    return g(sum(t)) if t else F(0)
def M(f,t):
    return sum((avg(lambda u:g(sum(t)+u)*f(tuple(sorted(minus(t,i)+(u,)))))
                for i in range(len(t))),F(0))

# First build kernels recursively by Wick multiplication.
@lru_cache(None)
def kernel(j,t):
    if j<0 or len(t)>j or (j-len(t))%2:
        return F(0)
    if j==0:
        return F(1)
    f=lambda s:kernel(j-1,s)
    rhs=C(f,t)+A(f,t)-a*kernel(j-2,t)-b*kernel(j-4,t)
    if not t:
        assert rhs==0
    return G(t)*rhs

@lru_cache(None)
def GM2(t):
    return G(t)*M(lambda q:kernel(2,q),t)
tested=0
for j in range(1,6):
    for r in range(j+1):
        for t in combinations_with_replacement(range(N),r):
            rhs=G(t)*C(lambda q:kernel(j-1,q),t)
            if j==3 and r==1:
                rhs+=g(t[0])*h(t[0])
            if j==4:
                rhs+=GM2(t)
            if j==5:
                rhs+=G(t)*(M(lambda q:kernel(3,q),t)+A(GM2,t)-b*kernel(1,t))
            assert rhs==kernel(j,t)
            tested+=1
for k in range(N):
    full=avg(lambda p:avg(lambda q:g(k+q)*g(k+q+p)*(
        g(k+p)*(g(k)+g(p))+g(q+p)*(g(q)+g(p)))))
    assert full==A(GM2,(k,))
    assert avg(lambda p:avg(lambda q:g(k+q)*g(k+q+p)*g(k+p)))==triple(k)
print("a, b, D(1):",a,b,triple(1))
print("Exact Wick recursion comparisons:",tested,"and contraction checks:",N)
