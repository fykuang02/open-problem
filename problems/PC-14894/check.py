"""Exact rational verification for the two neighboring Thomson energies."""
from fractions import Fraction as F
from math import comb, isqrt

SCALE = 10**8
CUT = F(4, 25)
# a, (y, v, w) for k<=4, (y, v, w) for k>=5
DATA = {
    11: ([51742973, 27712640, 11656868, 2928550, 0, 0, 311089, 176938, 0, 0],
         ([-970181, -187060, 407990, 265798, 0, 0, 43745, 3848, 0, 0],
          83493533, 82680401),
         ([493552, 100584, -218566, -146427, 0, 0, -21776, -1725, 0, 0],
          82591724, 83591346)),
    13: ([56488740, 33353797, 16757922, 6533960, 1535691, 0, 0, 193304, 163665, 47752],
         ([-345306, -190843, 12568, 77752, 17481, 0, 0, 4784, -5728, -251],
          84997804, 84897059),
         ([-42367, -25015, -12568, -4900, -1152, 0, 0, -145, -123, -8],
          84843047, 85062199))
}
RELAXED = {
    11: [(-100, 2278155), (-99, 5190384), (-65, 11745004), (-64, 1691294),
         (-42, 27954124), (-41, 3946934), (41, 32903167), (42, 14290936)],
    13: [(-100, 2919887), (-91, 8662368), (-90, 787873), (-50, 3074025),
         (-49, 22520715), (-21, 17166871), (-20, 4025332), (49, 26059987),
         (50, 14782944)]
}


def mul(p, q):
    r = [F(0)] * (len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i+j] += x*y
    return r


def add(*polys):
    result = [F(0)] * max(map(len, polys))
    for p in polys:
        for i, x in enumerate(p):
            result[i] += x
    return result


def evaluate(p, x):
    return sum(c*x**i for i, c in enumerate(p))


P = [[F(1)], [F(0), F(1)]]
for l in range(1, 10):
    P.append(add(mul([0, F(2*l+1, l+1)], P[l]),
                 mul([F(-l, l+1)], P[l-1])))
assert all(evaluate(p, F(1)) == 1 for p in P)


def bernstein(p, lo, hi):
    n = len(p)-1
    q = [sum(p[j]*comb(j, i)*lo**(j-i)*(hi-lo)**i for j in range(i, n+1))
         for i in range(n+1)]
    return [sum(q[j]*F(comb(i,j), comb(n,j)) for j in range(i+1))
            for i in range(n+1)]


def certify(b, depth=0):
    if min(b) > 0:
        return 1
    assert b[0] > 0 and b[-1] > 0 and depth < 24
    left, right = [b[0]], [b[-1]]
    while len(b) > 1:
        b = [(x+y)/2 for x, y in zip(b, b[1:])]
        left.append(b[0])
        right.append(b[-1])
    return certify(left, depth+1) + certify(right[::-1], depth+1)


def bound(n):
    a0, *rows = DATA[n]
    a = [F(x, SCALE) for x in a0]
    assert all(x >= 0 for x in a)
    scores, leaves = [], []
    for idx, (y0, v0, w0) in enumerate(rows):
        y = [F(t, SCALE) for t in y0]
        v, w = F(v0, SCALE), F(w0, SCALE)
        assert all(x or not z for x, z in zip(a, y))
        terms = [mul([x-z], p) for p, x, z in zip(P[1:], a, y)]
        for c, lo, hi in ((v, F(-1), CUT), (w, CUT, F(1))):
            p = add([c], *terms)
            err = add([F(1)], mul([-2, 2], mul(p, p)))
            leaves.append(certify(bernstein(err, lo, hi)))
        penalty = F(n, 4)*sum(z*z/x for x, z in zip(a, y) if x)
        for k in (range(5) if idx == 0 else range(5, n)):
            scores.append(((n-1-k)*v+k*w-sum(a)+sum(y)-penalty)/(n-1))
    print(n, "Bernstein leaves", leaves, "min count", scores.index(min(scores)),
          "lower bound in millionths", min(scores)*10**6//1)
    return min(scores)


def sqrt_lo(x):
    scale = 10**12
    return F(isqrt((x*scale**2)//1), scale)


def kernel_lo(t):
    return sqrt_lo(1/(2-2*t))


def relaxed(n):
    total = sum(w for _, w in RELAXED[n])
    atoms = [(F(t,100), F(w,total)) for t, w in RELAXED[n]]
    assert sum(w for _, w in atoms) == 1
    for p in P[1:]:
        assert 1+(n-1)*sum(w*evaluate(p,t) for t,w in atoms) >= 0
    count = (n-1)*sum(w for t,w in atoms if t >= CUT)
    assert count.denominator != 1
    return sum(w*(kernel_lo(t)+F(1,10**12)) for t,w in atoms)


epsilon = F(1, 10**12)
t = sqrt_lo(F(1,5))
ico_lo = (F(1,2)+5*kernel_lo(t)+5*kernel_lo(-t-epsilon))/11
ico_hi = (F(1,2)+5*kernel_lo(t+epsilon)+5*kernel_lo(-t)+10*epsilon)/11
assert F(7449280,10**7) < ico_lo < ico_hi < F(7449281,10**7)
e11, e13 = bound(11), bound(13)
assert e11 > F(736541,10**6) and e13 > F(753375,10**6)
assert e11+e13-2*ico_hi > F(59,10**6)
u = relaxed(11)+relaxed(13)
assert u < F(148974,10**5) < 2*ico_lo
print("strict Coulomb defect > 59/1000000")
print("fractional rows feasible through degree 10, sum < 1.48974")
