"""Integer verification of a finite potential on all binary 13-bit states."""
from fractions import Fraction as F

weights=(55,44,38,28,21,18,12,8,7,4,2,2,1)
N=1<<len(weights)
assert sum(weights[1:])==185
edges=[]
for u in range(N):
    dots=sum(c*((u>>i)&1) for i,c in enumerate(weights))
    for x in (0,1):
        v=(2*u+x)%N
        edges.append((u,v,28-146*x+x*dots))
h=[0]*N
for r in range(39):
    g=h.copy()
    for u,v,c in edges:
        g[v]=min(g[v],h[u]+c)
    h=g
residuals=[c+h[u]-h[v] for u,v,c in edges]
print("states, edges, potential range",N,len(edges),min(h),max(h))
print("minimum slack, tight edges",min(residuals),residuals.count(0))
assert min(residuals)>=0

def poly(x,p,q,a):
    return (185+55*a)*x*x-2*p*x+q

def bracket(s,t,p,q,a):
    x,y=F(s),F(t)
    assert poly(x,p,q,a)>0>poly(y,p,q,a)
    print("alpha",a,"smaller root in",s,t)
bracket("0.32861321","0.32861322",73,28,0)
bracket("0.66330912","0.66330913",167,122,F(3,4))
assert (326-822*F("0.32869"))**2>3115 and 326-822*F("0.32869")>0
print("quoted exclusion upper bound exceeds 0.32869")
