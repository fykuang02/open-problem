from fractions import Fraction as F

def E(x, upper=False):
    x=F(x)
    if x<0: return 1/E(-x,not upper)
    t=s=F(1)
    for k in range(1,41):
        t*=x/k
        s+=t
    return s+(t*x/41)/(1-x/42) if upper else s

def gap(a,x,b,y):
    assert F(a)*E(x)>F(b)*E(y,True)

z=E(3)+3*E(-1)+4
zu=E(3,True)+3*E(-1,True)+4
v=(9*E(3)+3*E(-1))/zu-((3*E(3,True)-3*E(-1))/z)**2
assert v>F('1.70')
print("capacity at h=J=1/2 exceeds", int(10**7*v)/10**7)
gap('.64','.64',5*F('2.64'),'-2.64')
gap('.67','.67',7*F('2.67'),'-2.67')
gap('.12',0,'5.8','-3.9')
gap('1.2','.6',3+3*F('2.64')*E('-1.64',True),-1)
gap(F('3.4')*F('6.68'),'-3.4',F('.2')*F('3.55'),'-.2')
gap(F('2.7')*F('5.98'),'-2.7',F('.4')*F('3.75'),'-.4')
for a,b in [('.2','.1'),('.4','.16')]:
    gap(F(a)*(F('3.28')+F(a)),-F(a),F(b)*F('3.35'),b)
print("simplex, multiplier, centering and root separation bounds passed")

from itertools import product, combinations
from math import exp
for n in range(3,10):
    seen=set()
    for spins in product((-1,1), repeat=n):
        pairs=list(zip(spins,spins[1:]+spins[:1]))
        y=[int(a!=b) for a,b in pairs]
        for i,(a,b) in enumerate(pairs):
            x,z=(a<0),(b<0)
            assert (x+z-y[i],x+y[i]-z,z+y[i]-x)==tuple(2*(v==(a,b)) for v in ((-1,-1),(-1,1),(1,-1)))
        assert sum(y)%2==0
        f=[sum(y)//2-t for t in y]
        assert min(f)>=0
        seen.update(j for j,t in enumerate(f) if t)
        for j,k in combinations(range(n),2):
            assert f[j]+f[k]==sum(y)-y[j]-y[k]
    assert len(seen)==n
print("triangle and rim identities passed for every spin string, n=3..9")

def example(eps):
    rows=[]
    for s in product((-1,1),repeat=5):
        y=[int(a!=b) for a,b in zip(s,s[1:]+s[:1])]
        q=sum(y)//2-y[2]
        h=(10-eps)*q+sum(0.03*(i+1)*y[i]+0.08*(s[i]<0) for i in range(5))
        rows.append((h,q,exp(-h)))
    z=sum(w for h,q,w in rows)
    m=sum(h*w for h,q,w in rows)/z
    c=sum((h-m)**2*w for h,q,w in rows)/z
    grad=sum(q*((h-m)**2-2*(h-m)-c)*w for h,q,w in rows)/z
    return c,grad

eps=1.e-4
slope=(example(eps)[0]-example(-eps)[0])/(2*eps)
assert slope>0 and abs(slope-example(0)[1])<1.e-9
print("capacity derivative positive and matched central difference")
