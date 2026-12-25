"""Exact arithmetic test of the guarded anchor and the mark inversion."""
from fractions import Fraction as Q
from itertools import product


def support(s, row):
    windows = [set(product(range(i, i+s), range(row, row+s)))
               for i in range(3)]
    return set.union(*windows), set.intersection(*windows)


def priority_counts(s):
    # Rank just two anchors, the winners in the two unions.
    # A shared winner must be the overall maximum.
    # A distinct first winner must lie outside the other union.
    A, I = support(s, 0)
    B, J = support(s, 1)
    u = len(A | B)
    mass = same = diff = surv = Q(0)
    for x, y in product(A, B):
        w = Q(1, u) if x == y else (
            Q(x not in B, u * len(B)) + Q(y not in A, u * len(A)))
        mass += w
        if x in I:
            surv += w
            if y in J:
                if x == y:
                    same += w
                else:
                    diff += w
    assert mass == 1
    a = Q(s-2, s+2)
    b = Q((s-2)*(s-1), (s+2)*(s+1))
    c = 2*a*Q(s-2, (s+2)*(s+1))
    assert (surv, same, diff) == (a, b, c)
    return a, b, c


for side in (3, 5, 7, 9, 11):
    a, b, c = priority_counts(side)
    print(f"side {side}: a={a} b_y={b} c_y={c}")

rho, py = Q(1, 3), Q(1, 5)
q = rho/a
v = (py - c*q*q)/b
assert 0 < v < q < Q(1, 2)

# With probability 1-2q the mark is empty. Otherwise toss a fair
# phase and use horizontal parity alone or the sum of both parities.
weights = [1-2*q, 2*v, 2*(q-v)]
assert min(weights) > 0 and sum(weights) == 1
print("weights", *weights)
for x, y in product(range(10), repeat=2):
    one = horizontal = vertical = Q(0)
    for typ, phase in product(range(3), range(2)):
        def mark(i, j):
            return int(typ != 0 and (i + (typ-1)*j + phase) % 2 == 0)
        base = weights[typ]*mark(x, y)/2
        one += base
        horizontal += base*mark(x+1, y)
        vertical += base*mark(x, y+1)
    assert (one, horizontal, vertical) == (q, 0, v)
    assert (a*one, b*vertical + c*one**2) == (rho, py)
print(f"q={q} v_y={v} -> rho={rho} p_x=0 p_y={py} range=12")
