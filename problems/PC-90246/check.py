from itertools import product,combinations
from fractions import Fraction as F
def marks(D,a):
    k=len(D)
    w={2:F(1),3:F(1,2),4:F(1,4)}[k]
    for i,j in combinations(D,2):
        if (i in a)!=(j in a):
            yield [(i,j)],w
    if k==4:
        for i in D:
            if all((i in a)!=(j in a) for j in D if j!=i):
                yield [(i,j) for j in D if j!=i],w
for k in (2,3,4):
    D=tuple(range(k))
    for bits in product((0,1),repeat=k):
        a={i for i in D if bits[i]}
        assert sum(w for _,w in marks(D,a))==int(0<len(a)<k)
# 3 by 3 torus
V=set(range(9))
N={i:{(i+3)%9,(i-3)%9,3*(i//3)+(i+1)%3,3*(i//3)+(i-1)%3} for i in V}
legal=[]
for bits in product((0,1),repeat=9):
    a={j for j in V if bits[j]}
    if all((i in a)==(not N[i]&a) for i in V):legal.append(a)
assert len(legal)>1
rhs=[F(0)]*9
for a,b in product(legal,repeat=2):
    D=a^b
    if 0 not in D:continue
    edges=[(i,j) for i in D for j in N[i]&D if i<j]
    choices=[list(marks(tuple(N[i]&D),a)) for i in V-(a|b) if not N[i]&(a&b)]
    for selection in product(*choices):
        links=edges.copy()
        w=F(1)
        for add,r in selection:
            links+=add
            w*=r
        parity={0:1}
        for _ in V:
            for i,j in links:
                if i in parity:parity[j]=-parity[i]
                if j in parity:parity[i]=-parity[j]
        assert all(parity.get(i,0)==-parity.get(j,0) for i,j in links)
        for i,x in parity.items():rhs[i]+=w*x
for i in V:
    lhs=sum((int(0 in a)-int(0 in b))*(int(i in a)-int(i in b)) for a,b in product(legal,repeat=2))
    assert rhs[i]==lhs
print('local colorings',4+8+16,'torus fillings',len(legal))
print('signed identities for all nine target sites passed')
