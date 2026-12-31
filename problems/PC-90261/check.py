"""Enumerate all walk pairs and verify every specified joint mark probability."""
from itertools import product
from fractions import Fraction as Q
from math import comb,prod
def mask(p):
    a=[0]
    for u in p: a.append(a[-1]+u)
    return sum(1<<i for i,v in enumerate(a) if v==min(a[:i+1]))
def c(t): return Q(comb(t,t//2),2**t)
for m in (1,3,5,7):
    up=[mask(p) for p in product((-1,1),repeat=m)]
    down=[sum(((z>>i)&1)<<(m-i) for i in range(m+1)) for z in up]
    freq=[0]*(1<<(m+1))
    for x,y in product(up,down):
        freq[x&y]+=1
    raw=freq.copy()
    for i in range(m+1):
        for x in range(len(freq)):
            if not (x>>i)&1: freq[x]+=freq[x|(1<<i)]
    for x in range(1,len(freq)):
        a=[i for i in range(m+1) if (x>>i)&1]
        assert Q(freq[x],4**m)==c(a[0])*c(m-a[-1])*prod(c(j-i)**2 for i,j in zip(a,a[1:]))
    print(m,"steps,",len(freq)-1,"joint tests passed")

    d=[c(i)**2 for i in range(m+1)]
    a=[]
    for i in range(m+1):
        a.append(c(i)-sum(a[j]*d[i-j] for j in range(i)))
        assert 0<=a[-1]<=c(i)/sum(d[:i+1])
    for i in range(m+1):
        for r in range(m-i+1):
            count=sum(v for x,v in enumerate(raw) if (x&-x)==1<<i and x.bit_length()==i+r+1)
            assert Q(count,4**m)==a[i]*d[r]*a[m-i-r]
    print("first-last tests passed")
