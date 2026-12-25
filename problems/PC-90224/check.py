from fractions import Fraction as F
from itertools import product
from math import factorial,asinh
x,z,c=map(F,('1.2734','0.57093','2.38825'))
assert max(1/x+x/4+9*z/4,1/z+x/2)<c
a=1/F('2.455')
# Bound sinh(a) above by the first five terms and a geometric tail.
s=sum(a**k/factorial(k) for k in range(1,10,2))
assert c*(s+a**11/factorial(11)/(1-a*a/156))<1
print('certified v < 2.455, numerical v = %.9f'%(1/asinh(1/float(c))))
def left(p):
    return next(i for i,v in enumerate(p) if v)
# Pauli letters modulo phase are the two-bit xor group.
for n in range(2,8):
    parents={}
    costs={}
    for p in product(range(4),repeat=n):
        if not any(p):continue
        for i,t in product(range(n-1),range(1,4)):
            if sum(v not in (0,t) for v in p[i:i+2])!=1:continue
            q=p[:i]+(t^p[i],t^p[i+1])+p[i+2:]
            d=left(p)-left(q)
            assert abs(d)<=1
            if d!=1:continue
            assert q not in parents and q[left(q)]==t
            parents[q]=p
            w=F(3 if t==3 else 1,2)
            r=z if t==3 else x
            costs[p]=costs.get(p,0)+w*w*r
            costs[q]=costs.get(q,0)+1/r
    assert max(costs.values())<c
    print(n,len(parents),'directed growth edges, certificate passed')
