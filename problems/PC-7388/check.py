"""Finite DLR entropy decomposition and countable-weight diagnostics."""
from itertools import product
from fractions import Fraction as F
import numpy as np
from threadpoolctl import threadpool_limits

threadpool_limits(limits=1)
states = np.array(list(product((-1, 1), repeat=3)))
a, b, c = states.T
inside = np.array([a, b, a*b, c, a*b*c])
outside = np.array([b, c, a*b, a, b*c])
coupling = np.array([2.0, -1.7, 1.3, 0., -.27])
groups = [np.where((a == x) & (b == y))[0] for x, y in product((-1, 1), repeat=2)]
assert len(np.unique(inside[:3].T, axis=0)) == len(groups) == 4


def joint(t):
    h = coupling.copy()
    h[3] = t
    # Different exterior weights leave the DLR law of the inside unchanged.
    exponent = .3*(a*c)[:, None] + (inside.T*h) @ outside
    mass = 0
    for prob, extra in [(.3, .75*a-.2*b), (.7, -.55*c+.25*a*b)]:
        weight = np.exp(exponent + extra)
        mass += prob * weight/weight.sum()
    return mass, h


def mutual(p):
    return np.sum(p*np.log(p/(p.sum(0, keepdims=True)*p.sum(1, keepdims=True))))


def test(t):
    p, h = joint(t)
    cov = np.zeros(5)
    residual = kl = 0.
    for g in groups:
        total = p[g].sum()
        block = p[g]/total
        residual += total*mutual(block)
        cov += total*((inside[:, g]@block*outside).sum(1)
                      -(inside[:, g]@block.sum(1))*(outside@block.sum(0)))
        w = block.sum(0)
        cond = block/w
        kl += total*np.sum((block-block.sum(1, keepdims=True)*w)*np.log(cond))
    assert np.max(np.abs(cov[:3])) < 1e-12
    assert abs(h@cov-kl) < 1e-12 and residual <= kl+1e-12
    assert mutual(p) <= 2*np.log(2)+kl+1e-12
    return cov[3]


grid = np.linspace(-1., 1., 121)
slopes = np.diff([test(t) for t in grid])/np.diff(grid)
assert max(abs(slopes)) < 8
print("3 strong crossing parities, 2 bits. Conditional KL matched at 121 weak couplings.")
print(f"max secant slope on grid = {max(abs(slopes)):.7f}")

weights = [[F(1, 2), F(1, 2), 0], [0, F(1, 2), F(1, 2)], [F(1, 2), 0, F(1, 2)]]


def collision(mult):
    avg = [F(0)]*3
    for row in weights:
        w = [row[0]*mult, *row[1:]]
        for i in range(3):
            avg[i] += w[i]/sum(w)/3
    return sum(x*x for x in avg)


assert collision(1) == F(1, 3) and collision(2) > collision(1)
print("collision changes under a tilt despite equal initial masses:", collision(1), collision(2))
# beta=1. Truncated second moment=3 (r^(-9/4)-r^(-3)).
for n in (100, 10000, 1000000):
    r = np.arange(1., n+1)
    tail = r**(-9/4)
    score = np.sum(r*(np.log(2)*tail+24*(tail-r**(-3))))
    absolute = np.sum(3*r**(-.5))
    assert score < (np.log(2)+24)*5
    print(f"pair half-cut to {n}: truncated score {score:.5f}, absolute sum {absolute:.5f}")
