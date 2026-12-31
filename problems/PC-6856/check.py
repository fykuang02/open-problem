"""Finite clock check. Shifted offset laws and overlap on small lengths."""
from fractions import Fraction as F
from itertools import product
from collections import Counter

def select(n):
    k=n.bit_length()
    c=Counter()
    for coins in product([0,1],repeat=k):
        live=list(range(1,n+1))
        for u in coins:live=live[u::2]
        assert len(live)<=1
        c[live[0] if live else n]+=1
    assert set(c)==set(range(1,n+1))
    return c

def conv(c,d):
    ans=Counter()
    for x,v in c.items():
        for y,w in d.items():ans[x+y]+=v*w
    return ans

for n in range(2,129):
    k=n.bit_length()
    h=n*k
    a,b=select(n),select(k)
    c=Counter({2*n*(j-1)+n*t+i-1:a[i]*b[j] for i in a for j in b for t in range(2)})
    assert len(c)==2*h and sum(c.values())==2**(k+k.bit_length()+1)
    assert min(c.values())*8*h>=sum(c.values())
    if n<=8:
        d=Counter({0:1})
        for _ in range(8):d=conv(c,d)
        z=sum(min(d[j],d[j+3*h]) for j in list(d))
        assert z>0
        print(n,"overlap, 8 epochs and displacement 3h",round(float(F(z,sum(d.values()))),6))
print("all offset laws through n=128 passed")
