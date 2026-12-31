from itertools import combinations, product
from fractions import Fraction as F
edges=list(combinations(range(4),2))
def connected(bits):
    S={0}
    for _ in range(4):
        for f,(x,y) in zip(bits,edges):
            if f and (x in S or y in S):
                S.update([x,y])
    return 3 in S
def components(bits):
    u=list(range(4))
    for f,(x,y) in zip(bits,edges):
        if f:
            a,b=u[x],u[y]
            u=[a if t==b else t for t in u]
    return len(set(u))
for v in [F(1,4),F(1),F(7)]:
    Z=C=D=M=P=F(0)
    for bits in product((0,1),repeat=6):
        w=3**components(bits)*v**sum(bits)
        Z+=w; M+=w*sum(bits)
        if not connected(bits):
            continue
        C+=w; D+=w*sum(bits)
        P+=w*sum(b and not connected(bits[:i]+(0,)+bits[i+1:]) for i,b in enumerate(bits))
    lhs=D/C-M/Z
    rhs=3/(3+v)*P/C
    assert lhs>=rhs>0
    print("K4 q=3, weight",v,"log-weight response",lhs,"pivotal lower bound",rhs)
