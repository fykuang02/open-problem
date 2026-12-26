from fractions import Fraction as F
from itertools import product
from math import log, prod
from functools import lru_cache


def edges(L, start=(0, 0, 0)):
    if L == 1:
        return
    h = L // 2
    for v in product(range(2), repeat=3):
        yield from edges(h, tuple(x + h*i for x, i in zip(start, v)))
        if any(v):
            a = tuple(x+h-1+i for x, i in zip(start, v))
            z = v.index(1)
            yield a, tuple(x-(i == z) for i, x in enumerate(a))


def subtrees(L, masks=False):
    adj = {}
    for x, y in edges(L):
        assert sum(abs(a-b) for a, b in zip(x, y)) == 1
        adj.setdefault(x, []).append(y)
        adj.setdefault(y, []).append(x)
    order = [(0, 0, 0)]
    parent = {order[0]: None}
    for x in order:
        for y in adj[x]:
            if y != parent[x]:
                assert y not in parent
                order.append(y)
                parent[y] = x
    assert len(adj) == len(order) == L**3
    s = {x: (1 << j if masks else 1) for j, x in enumerate(order)}
    for x in order[:0:-1]:
        s[parent[x]] += s[x]
        yield s[x]


for L in (2, 4, 8, 16, 32):
    cost = sum(log(2+s)**2 for s in subtrees(L))/L**3
    print('L', L, 'squared log cost per site', round(cost, 6))


def cumulant(S, moment):
    @lru_cache(None)
    def kappa(s):
        pivot = s & -s
        val = moment(s)
        a = (s-1) & s
        while a:
            if a & pivot:
                val -= kappa(a)*moment(s ^ a)
            a = (a-1) & s
        return val
    return kappa(S)


def parity(s):
    return bin(s).count('1') % 2


ds = tuple(subtrees(2, True))
t = F(3, 4)
u = cumulant(255, lambda s: 0 if parity(s) else t**sum(parity(m & s) for m in ds))
u1 = cumulant(255, lambda s: 1-parity(s))
low = abs(u1) * t**sum(bin(m).count('1') for m in ds)
assert u1 == -272 and -u >= low > 0
print('eight-site tree cumulant', u, 'magnitude lower bound', low)

# A four-cycle with two extra edges joining the same external spin.
links = [(0, 1, 3), (1, 2, -2), (2, 3, 1), (3, 0, 1), (0, 4, -1), (2, 4, 2)]
signs = list(product([-1, 1], repeat=5))
w = [prod(5 + a*s[i]*s[j] for i, j, a in links) for s in signs]


def expect(f):
    return F(sum(p*f(s) for p, s in zip(w, signs)), sum(w))


u4 = cumulant(15, lambda m: expect(lambda s: prod(s[i] for i in range(4) if m >> i & 1)))
coef = []
for e in signs:
    def raw(r):
        return expect(lambda s: sum(a*b for a, b in zip(s, e))**r)
    coef.append((raw(4)-3*raw(2)**2)/24)
hat = sum(v*prod(e[:4]) for v, e in zip(coef, signs))/32
var = sum(v*v for v in coef)/32-(sum(coef)/32)**2
assert u4 == hat != 0 and var >= hat**2
print('fourth-order gauge projection = direct cumulant', hat)
print('gauge variance', round(float(var), 9), 'projection square', round(float(hat**2), 9))
