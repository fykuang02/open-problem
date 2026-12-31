# Test wiring at a screening cycle via exact random-cluster weights.
from itertools import product
from fractions import Fraction as Q
# Inner vertex 0 sees circuit 1,2,3,4. Exterior 5,6 may be wired.
# 7 is an interior pinned vertex, physically wired to 1.
E=[(0,1),(0,2),(0,7),(7,4),(1,5),(3,6),(5,6)]
def prob(artificial,contact):
    den=num=0
    for bits in product((0,1),repeat=len(E)):
        v=list(range(8))
        for a,b in [(1,2),(2,3),(3,4),(4,1)]+([(7,1)] if contact else [(7,5)])+([(5,6)] if artificial else [])+[e for e,u in zip(E,bits) if u]:
            v=[v[a] if x==v[b] else x for x in v]
        z=2**len(set(v))*3**sum(bits)
        den+=z
        num+=bits[0]*z
    return Q(num,den)
assert prob(1,1)==prob(0,1)
assert prob(1,0)!=prob(0,0)
print("contact",prob(1,1),"separate",prob(1,0),prob(0,0))
for i in range(1,8):
    g=Q(1,2**i)
    d=1+g/8
    assert d<1+g and d+d*(1-g)/(2-d)<2
print('shell inequalities verified at seven sample exponents')
