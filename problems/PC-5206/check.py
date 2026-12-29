from fractions import Fraction as F
from itertools import product
from math import ceil

def check_rect(w,layers):
    for s in product((-1,1),repeat=w*layers):
        rows=[s[j:j+w] for j in range(0,len(s),w)]
        v=sum(x!=y for x,y in zip(s,s[w:]))
        horizontal=[sum(x!=y for x,y in zip(r,r[1:])) for r in rows]
        j=horizontal.index(min(horizontal))
        assert layers*horizontal[j]<=sum(horizontal)
        ends=sum(x!=y for z in (0,-1) for x,y in zip(rows[z],rows[j]))
        assert ends<=v
    print('patterns tested',w,layers,2**(w*layers))
check_rect(3,4)
check_rect(4,3)
for d in (2,3,5):
    for b in (F(1,2),F(99,100)):
        a=F(1)
        delta=a-b
        eps=a*delta/(32*b)
        K=ceil(2*(d-1)*max(1,8*b/delta))
        for h in (1,4,25):
            w=K*(h+1)
            A=w**(d-1)
            B=2*(d-1)*(h+1)*w**(d-2)
            assert B<=A and b*B<=delta*A/8
            assert eps*b*(2*A+B)/a+b*B<=7*delta*A/32
        print('dimension, outer bound, K:',d,b,K)
