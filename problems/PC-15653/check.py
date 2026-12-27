from fractions import Fraction as Q
from math import log1p
for W in (4,8,16):
    n=W
    N=n*W
    count=sum((i//W-j//W)%n in (0,1,n-1) for i in range(N) for j in range(i,N))
    assert 2*count==3*N*W+N
    E,F=Q(-1,2),Q(3,4)
    a,b=Q(2,N),Q(-1,N)
    alpha=(a-b)/(E-F)
    beta=a-alpha*E
    for x in [Q(3,5),Q(-4,3)]:
        for en,move in [(E,a),(F,b)]:
            y=(1+alpha)*(x-en)+move
            assert y==(1+alpha)*x+beta-en
    loss=.5*count*(2*alpha+alpha**2-2*log1p(alpha))+1.5*N*W*beta**2
    assert 0<loss<100*W/N
    print(W,N,count,"affine maps exact, KL bound verified")
