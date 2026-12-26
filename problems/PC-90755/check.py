"""Exact finite trees with arbitrary label overlaps and a hidden connector."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

# A node stores its union, fraction of occupied leaves, and the weighted
# leaf expectation. Outside connections can erase a failure at any node.
def compress(children, merged=False):
    labels = 0
    common = children[0][0]
    for labs, _, _ in children:
        labels |= labs
        common &= labs
    b = len(children)
    weight = F(b, b-1) if not common and not merged else F(1)
    hit = sum(q for _,q,_ in children)/b
    moment = weight*sum(m for _,_,m in children)/b
    assert moment <= labels.bit_count()
    return labels,hit,moment


def leaf(x):
    return x,F(bool(x)),F(x.bit_count())


# Exhaust all 4^8 assignments for two labels on eight cubic children,
# including overlaps, and all binary depth-three trees with the same leaves.
hist = Counter()
for leaves in product(range(4), repeat=8):
    row = [leaf(x) for x in leaves]
    t = compress(row)
    u = compress(row, merged=True)
    assert t[2] >= u[2]
    hist["sharp"] += t[2] == t[0].bit_count() and bool(t[0])
    hist["strict"] += t[2] < t[0].bit_count()
    while len(row) > 1:
        row = [compress(row[j:j+2]) for j in range(0,len(row),2)]
    assert row[0][1] == t[1]
print("8 children, 2 labels, trees per geometry", 4**8)
print("cube: sharp nonempty", hist["sharp"], "strict", hist["strict"])

# Sharpness at every depth for 8 children. One label repeats in seven
# subtrees and is absent in the eighth. Empty subtrees stay empty.
a, z = leaf(1), leaf(0)
for m in range(1,65):
    a = compress([a]*7+[z])
    assert a[2] == 1 and a[1] == F(7,8)**m
print("saturation through m=64, occupied fraction %.10f" % a[1])

# Uniform delta=1/4 and tail past K=20 at most 1/32.
# Choose m a multiple of eight so the exponent is integral.
for k in range(1,10000):
    err = 20*F(7,8)**k
    if err < F(1,32):
        print("example m",8*k,"failure lower bound %.8f" % (F(1,8)-F(1,32)-err))
        assert F(1,8)-F(1,32)-err > F(1,16)
        break
