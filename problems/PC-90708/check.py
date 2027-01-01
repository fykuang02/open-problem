from fractions import Fraction as F
from itertools import product
u = F(1,16)
energy = (F(1,4)+u/(2*(1+u*u)))/2+F(3,8)*((1-u*u)/(1+u*u))**2
assert energy > F(1,2)
print("trial minus energy per site",energy)
# For 0<=t<=1 the terms of cosh(t)-1 have ratio <= 1/12.
assert F(1,2)/(1-F(1,12))<1
def run(w):
    return max(map(len, (''.join(map(str,w+w))).replace('0',' ').split()+['']))
count=0
for n in range(2,15,2):
    for w in product((0,1), repeat=n):
        if min(w)==max(w):
            continue
        def longest(w):
            return min(n,max(run(w),run(tuple(1-i for i in w))))
        ok=False
        for cut in range(n):
            x=w[cut:]+w[:cut]
            a,b=x[:n//2],x[n//2:]
            p,q=a+a[::-1],b+b[::-1]
            assert sum(p)+sum(q)==2*sum(w)
            if max(longest(p),longest(q))>longest(w):
                ok=True
                break
        assert ok
        count+=1
print("mixed words admitting a longer reflected run",count)
