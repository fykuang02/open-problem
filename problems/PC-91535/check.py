from fractions import Fraction as F
from itertools import product

def evaluate(edges,verts,term=(0,1,2,3)):
    p=list(range(verts))
    cycles=0
    for a,b in edges:
        i,j=p[a],p[b]
        if i==j:cycles+=1
        else:p=[j if v==i else v for v in p]
    a,b,c,d=term
    return (cycles,int(p[a]==p[b]),int(p[c]==p[d]))
def C(edges,n,q,term=(0,1,2,3),fixed=()):
    ans=0
    for state in product([0,1],repeat=len(edges)):
        m,x,y=evaluate(list(fixed)+[e for i,e in enumerate(edges) if state[i]],n,term)
        r,_,z=evaluate(list(fixed)+[e for i,e in enumerate(edges) if not state[i]],n,term)
        ans+=q**(m+r)*x*(y-z)
    return ans
pool=[(0,2),(0,3),(1,3),(2,3),(0,1),(1,2)]
tests=0
for q in [F(1,7),F(2,3)]:
    for mask in range(64):
        E=[e for i,e in enumerate(pool) if (mask>>i)&1]
        for a in [0,1,2]:
            assert C(E+[(0,4),(4,a)],5,q)==C(E+[(0,a)],4,q)+2*C(E,4,q)
        fixed=[(2,4),(4,0),(0,2)]
        p=[0,1,0,3]
        assert C(E,5,q,fixed=fixed)==q*q*C([(p[a],p[b]) for a,b in E],4,q,p)
        tests+=4
loss=32*F(8,5)**6/720/(1-F(8,35))
assert 32*F(1,64)/(1-F(1,64))==F(32,63)<1 and loss<1
print(tests,"identities and both tail budgets verified. Second budget:",loss)
