"""Exact rational two-copy rotation on an exterior power."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations

m = 5
# Inputs have fixed number but are not single determinants.
u = {(0, 1): F(1, 3), (1, 3): F(2, 3), (2, 4): F(2, 3)}
v = {(0, 1): F(2, 3), (1, 3): F(-2, 3), (2, 4): F(1, 3)}
c = [F(3, 5), F(5, 13), F(1), F(7, 25), F(4, 5)]
s = [F(4, 5), F(12, 13), F(0), F(24, 25), F(3, 5)]
assert all(a*a + b*b == 1 for a, b in zip(c, s))


def rotate(state):
    out = defaultdict(F)
    for occ, z in state.items():
        tmp = {(): z}
        for label in occ:
            i = label % m
            coeff = (c[i], s[i]) if label < m else (-s[i], c[i])
            nxt = defaultdict(F)
            for row, a in tmp.items():
                for replica, b in enumerate(coeff):
                    j = m*replica + i
                    if j not in row:
                        sign = (-1)**sum(h > j for h in row)
                        nxt[tuple(sorted(row+(j,)))] += sign * a*b
            tmp = nxt
        for row, a in tmp.items():
            out[row] += a
    return {i: a for i, a in out.items() if a}


def reduced(state, i, j):
    def remove(k):
        return {tuple(x for x in occ if x != k): a*(-1)**occ.index(k)
                for occ, a in state.items() if k in occ}
    left, right = remove(i), remove(j)
    return sum((a*right.get(t,0) for t,a in left.items()), F(0))


def pair(state, i, j):
    return sum(a*a for occ,a in state.items() if i in occ and j in occ)


joint = {a+tuple(m+j for j in b): x*y for a,x in u.items() for b,y in v.items()}
out = rotate(joint)
assert sum(z*z for z in out.values()) == 1
masses = defaultdict(F)
for occ,z in out.items():
    masses[sum(x < m for x in occ)] += z*z
assert sum(masses.values()) == 1
assert all(len(occ) == 4 for occ in out)
print("first-copy number weights", [(i,str(masses[i])) for i in sorted(masses)])
exchange_sum = 0
for i in range(m):
    assert reduced(out,i,i)+reduced(out,i+m,i+m) == reduced(u,i,i)+reduced(v,i,i)
for i,j in combinations(range(m),2):
    b = s[i]**2*c[j]**2 + c[i]**2*s[j]**2
    direct = b*(reduced(u,i,i)*reduced(v,j,j)+reduced(u,j,j)*reduced(v,i,i))
    exchange = 4*s[i]*c[i]*s[j]*c[j]*reduced(u,i,j)*reduced(v,j,i)
    exchange_sum += abs(exchange)
    predicted = (1-b)*(pair(u,i,j)+pair(v,i,j))+direct-exchange
    assert pair(out,i,j)+pair(out,i+m,j+m) == predicted
assert exchange_sum > 0
print("density and ten pair identities exact, absolute exchange", exchange_sum)

for a,b in zip(c,s):
    value, gradient, angle_gradient = F(8,7), F(-7,3), F(2,9)
    left = (a*gradient-b*angle_gradient*value)**2
    right = (b*gradient+a*angle_gradient*value)**2
    assert left+right == gradient**2 + angle_gradient**2*value**2

for R in range(1,8):
    for radius in range(6*R, 70*R):
        # Pair distance is maximal for opposite points of equal radius.
        assert (F(radius,3)-R)/(4*radius) >= F(1,24)
        assert 0 <= (F(radius,2)-R)/radius <= F(1,2)
print("kinetic identity, integrated far-pair and direct-cost bounds exact")
