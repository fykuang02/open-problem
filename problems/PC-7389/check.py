from itertools import product
from fractions import Fraction as F
S=list(product((-1,1),repeat=5))
terms=[((0,2),2),((2,3,4),3),((1,4),F(1,2)),((0,),5),((0,1,2),F(1,3))]
def weight(x):
    w=F(1)
    for edge,r in terms:
        t=1
        for i in edge:t*=x[i]
        w*=F(r)**t
    return w
def normalize(d):
    Z=sum(d.values())
    return {x:v/Z for x,v in d.items()}
pi=normalize({x:weight(x) for x in S})
cost=max(__import__('math').prod(max(F(a),1/F(a))**4 for e,a in terms
         if min(e)<i<=max(e)) for i in range(6))
flow={}
for x,y in product(S,repeat=2):
    for i in range(5):
        z=y[:i]+x[i:]
        zz=y[:i+1]+x[i+1:]
        if z==zz:continue
        for j in (i,i+1):
            assert pi[x]*pi[y]<=cost*pi[y[:j]+x[j:]]*pi[x[:j]+y[j:]]
        flow[z,zz]=flow.get((z,zz),0)+pi[x]*pi[y]
assert all(v<=cost*min(pi[z],pi[w]) for (z,w),v in flow.items())
for k in (0,1,2,3):
    eta=normalize({x:F((1+i)**k) for i,x in enumerate(S)})
    tv=sum(abs(eta[x]-pi[x]) for x in S)/2
    defect=sum(abs(eta[z]*pi[w]-eta[w]*pi[z])/(pi[z]+pi[w]) for z,w in flow if z<w)
    assert tv<=2*cost*defect
print('states',len(S),'oriented steps',len(flow),'comparison factor',2*cost)
print('all rational splice, flow and TV tests passed')
