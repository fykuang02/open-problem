"""Check signs in the doubled auxiliary representation and moment error."""
from itertools import combinations, product
from fractions import Fraction as F

def create(z, i):
    if z >> i & 1:
        return 0, z
    return (-1)**bin(z & ((1 << i)-1)).count("1"), z | (1 << i)

def word(z, seq):
    sign = 1
    for i in reversed(seq):
        w,z = create(z,i)
        sign *= w
    return sign, z

m = 6
for k in range(1,4):
    signs = set()
    checked = 0
    for seq in combinations(range(m), k):
        both = [j for i in seq for j in (i, i+m)]
        states = [z for z in range(1<<m) if bin(z).count('1') == 2]
        for u,v in product(states,repeat=2):
            x,i = word(u, seq)
            y,j = word(v, seq)
            h,w = word(u+(v<<m),both)
            assert abs(h)==abs(x*y)
            if h:
                assert w == i+(j<<m)
                signs.add((-1)**k*h*x*y)
                checked += 1
    assert len(signs) == 1
    print('k',k,'nonzero matrix entries',checked,'common parity sign',signs.pop())

for k in range(1,11):
    n = 4*k*k*(12**k)
    assert F(2*k*k,n) == F(1,2*12**k)
    assert k*(k-1)//2 * F(4,n) <= F(2*k*k,n)
print("Moment reordering budget checked for k=1,...,10")
