from itertools import product,combinations
from random import Random
from math import log2,e
rng=Random(15820)
r=2
L=1<<r
n=5
perms=[rng.sample(range(L),L) for _ in range(1<<n)]
def word(u,i):
    x=u^(1<<i)
    return x+(perms[x][i]<<n)
assert len({word(u,i) for u in range(1<<n) for i in range(L)})==(1<<(r+n))
matches=0
for u,v in combinations(range(1<<n),2):
    for i,j in product(range(L),repeat=2):
        a,b=word(u,i),word(v,j)
        for S in range(1<<(r+n)):
            if (a^b)&~S:continue
            matches+=1
            D=(u^v)&~S
            if D:
                assert D&-D in [1<<i,1<<j]
            elif not (1<<i)&S:
                assert i==j and ((a^b)>>n).bit_count()<=S.bit_count()
            else:
                assert (1<<j)&S
print("outside-word matching tests",matches)
for m in [16,64,256]:
    for t in range(m//4+1):
        assert sum(((i+t)%m<m//2)!=((i-t)%m<m//2) for i in range(m))==4*t
print("Bell crossing counts passed")
eps=.2
H=-.125*log2(.125)-.875*log2(.875)
for r in [48,64,80]:
    L=1<<r
    b=r//8
    logm=L/128
    upper=log2(e)+L-(eps/3*L-2)*r*(1-H)+3+2*r+log2(b+1)+b*logm
    assert upper<0 and 2/L**.5<eps and eps/3+b/L<eps
    print("r",r,"upper log2[e P (D+1)] / L",round(upper/L,6))
