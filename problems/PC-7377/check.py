from fractions import Fraction as F
from collections import defaultdict

# x^4 - 6 x^2 y^2 + y^4 has one-step defect 1 on the square lattice.
def h(x, y):
    return x**4 - 6*x*x*y*y + y**4 - x*x - y*y

for x in range(-4, 5):
    for y in range(-4, 5):
        assert sum(h(x+i,y+j) for i,j in [(1,0),(-1,0),(0,1),(0,-1)]) == 4*h(x,y)
print("Quartic correction verified on 81 sites.")

# Two labels at 0 and 1, jump and sleep rates both 1 when alone.
# State tuples are (positions, awake bits). Retain the first exit.
law = {((0, 1), (1, 1)): F(1)}
for step in range(12):
    out = defaultdict(F)
    for (p, a), prob in law.items():
        if max(map(abs, p)) >= 3 or not any(a):
            out[p, a] += prob
            continue
        alone = p[0] != p[1]
        rate = sum(a)*(1+alone)
        for i in range(2):
            if not a[i]:
                continue
            if alone:
                b = list(a)
                b[i] = 0
                out[p,tuple(b)] += prob/rate
            for sign in (-1,1):
                q, b = list(p), list(a)
                q[i] += sign
                if q[0] == q[1]:
                    b = [1,1]
                out[tuple(q),tuple(b)] += prob/(2*rate)
    law = out
    moment = lambda f: sum(w*f(*p) for (p,a),w in law.items())
    assert sum(law.values()) == 1
    assert moment(lambda x,y:x+y) == 1
    assert moment(lambda x,y:x*y) == 0
    variance = moment(lambda x,y:(x+y-1)**2)
    assert variance == moment(lambda x,y:x*x+y*y-1)
print("Exact product and variance identities through 12 events.")
print("Stopped states", len(law), "variance", variance)
