from fractions import Fraction as F
from math import log,lgamma,sqrt,exp
# Four-state network, visible B->A. Enumerate simple intersecting excursions.
R={'A':{'B':2,'x':7,'y':3},'B':{'A':5,'x':2,'y':4},
   'x':{'A':3,'B':6,'y':2},'y':{'A':4,'B':1,'x':3}}
def prob(w):
    p=F(1)
    for i,j in zip(w,w[1:]):
        p*=F(R[i][j],sum(R[i].values()))
    return p
seen=set()
for v in ['ABxA','AByA','ABxyA','AByxA']:
    x=v[2]
    for u in ['AxBA','AyBA','AxyBA','AyxBA']:
        if x not in u:continue
        k=u.index(x)
        a,b=v[:2]+u[k:],u[:k]+v[2:]
        assert prob(u)*prob(v)==prob(a)*prob(b)
        assert (a,b) not in seen
        seen.add((a,b))
print(len(seen),'distinct switches with preserved probability')
for r in (1,2,4,64,4096):
    print(r,'scaled gamma peak %.8f'%(exp(r*log(r)-r-lgamma(r))/sqrt(r)))
