"""Two-edge exact test of the likelihood ratio under adaptive backward queries."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import log
nu = [F(2,3),F(1,3)]
def tr(x,y,r):
    return r*int(x==y)+(1-r)*nu[y]
def path(x):
    z = defaultdict(F)
    for a,b,c in product(range(2),repeat=3):
        z[a,b,c]=(nu[a] if x is None else tr(x,a,F(1,16)))*tr(a,b,F(1,2))*tr(b,c,F(1,2))
    return z
def table(x,y):
    z = defaultdict(F)
    for u,v in product(path(x).items(),path(y).items()):
        a,pa=u
        b,pb=v
        first=a[-1]^b[-1]
        h=(a,b)
        lo=[2,2]
        lo[first]=1
        if h[first][1]:
            lo[1-first]=0
            if h[1-first][0]:
                lo[first]=0
        z[tuple(h[i][lo[i]:] for i in range(2))]+=pa*pb
    return z
P=table(None,None)
assert sum(P.values())==1
for initial in product(range(2),repeat=2):
    Q=table(*initial)
    assert sum(Q.values())==1 and set(Q)==set(P)
    D=0
    for key,pr in P.items():
        prod=1
        for h,x in zip(key,initial):
            r=F(1,2**(7-len(h)))
            prod*=tr(x,h[0],r)/nu[h[0]]
        assert Q[key]==pr*prod
        D+=float(pr)*log(float(pr/Q[key]))
    print(initial,len(P),"transcripts, stationary-to-fixed KL",round(D,9))
assert 5*F(3,4)>2 and F(14,4)<8 and F(16,32)<1
