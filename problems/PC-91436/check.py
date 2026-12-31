from fractions import Fraction as F
from collections import defaultdict
from itertools import product

def gaps(s):
    a,b,c = sorted(s)
    return b-a, c-b

for rate in (1,2):
    for a,b in product(range(2,15),repeat=2):
        s={0,a,a+b}
        neighbors=defaultdict(F)
        for d in {x+i for x in s for i in (-1,1)}-s:
            t=s|{d}
            w={x:sum((x+i) in t for i in (-1,1)) for x in t}
            w={x:(rate if r==2 else 1) for x,r in w.items() if r}
            for x in w:
                if x==d:
                    continue
                q=gaps(t-{x})
                neighbors[q if min(q)>=2 else None]+=F(w[d]*w[x],sum(w.values()))
        expected={(a+i,b+j):F(1,2) for i,j in ((1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1))
                  if min(a+i,b+j)>=2}
        if min(a,b)==2:
            expected[None]=F(2*rate,rate+2)*((a==2)+(b==2))
        assert neighbors==expected
    print("rate",rate,"verified 169 gap pairs")
