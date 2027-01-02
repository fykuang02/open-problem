"""Check the centering Gram matrix and an explicit net exponent."""
from fractions import Fraction as F
from math import log,log1p,ceil

# One orthonormal parent and its prefix-orthogonal labels.
for K in (2,3,8,21):
    for a in range(K):
        for b in range(K):
            label=sum((F(i==a)-F(1,K))*(F(i==b)-F(1,K)) for i in range(K))
            assert label+F(1,K)==(a==b)
        assert sum((F(i==a)-F(1,K)) for i in range(K))==0
    assert 2*F(1,K)==F(1,K)+sum(F(1,K)**2 for _ in range(K))
eps=.1
for N in (256,512,1024):
    # alpha=1/4, beta=1/4, J=1, c=2^-20
    D=(1<<(3*N//4))-(1<<(N//4))
    g=2*(1<<(3*N//4-20))//N
    logcount=g*(log(2*N*N)+32*log1p(32*g/eps))+log(2+16*N*2**(N//4)/eps)+N/2*log(2)
    tail=-(D-1)*log1p(-(eps/4)**2)
    assert logcount<tail/4
    print(N,"net log / tail exponent",round(logcount/tail,5))
