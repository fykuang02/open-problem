"""Exact composition identities and slice geometry for triangle closure."""
from itertools import permutations, combinations
from math import factorial as fac, comb, e, log
from functools import cache


@cache
def S(d,r):
    return fac(d) if not r else sum(fac(j)*S(d-j,r-1) for j in range(1,d-r+1))


for d in range(2,8):
    hist=[0]*d
    for steps in permutations(range(d)):
        J=sum(max(steps[:j])<j for j in range(1,d))
        for r in range(J+1):
            hist[r]+=comb(J,r)
    assert hist==[S(d,r) for r in range(d)]
for d in range(2,61):
    assert all(S(d,r)<=4**r*fac(d-r) for r in range(d))
print("overlap expansion through dimension 7, composition majorants through 60")

for n in (2001,4096,10000):
    l=32*n//100
    for h in range(n+1):
        f1=max(h-2*l,0)
        f0=n-2*l-f1
        j=max(0,(355*n-500*h)//1000)
        assert 0<=j<=f0
        assert min(j,f0-j)>=.004*n or f1>=.03*n
        for diff in (min(l,h//2),min(l,(h+1)//2)):
            for y in (f1//2,(f1+1)//2):
                assert diff+y+j-2>=.35*n
                assert diff+y+j+2<=n/2+3
    print("target distances for all root separations",n)

for l in (2,3,4):
    flips=[sum(1<<i for i in inds) for k in (1,2)
           for inds in combinations(range(l),k)]
    mask=(1<<l)-1
    for y in range(1<<(2*l)):
        seeds_x=flips
        seeds_y=[y^(f<<l) for f in flips]
        assert len({s&mask for s in seeds_x})==len(flips)
        assert len({s>>l for s in seeds_y})==len(flips)
        for u in seeds_x:
            for v in seeds_y:
                w=(u&mask)|(v&~mask)
                assert w not in (0,y)
print("two slice families and target exclusions checked")
theta=.35
assert 4*e<11.2 and 2*(1-(1-1/11.2)**2)<.342<theta
rate=.32*log(1/theta)+16*.32**2*(1-theta)
assert rate>1.4>log(4)
print("pair failure exponent, union cost",rate,log(4))
for s in (1,2):
    f=log(2)+s*log(4*e/32)+(1+s)*log(1+s)-s
    assert abs(f-(0 if s==1 else log(54/64)))<1e-12
print("lower bound constant",e/32)
