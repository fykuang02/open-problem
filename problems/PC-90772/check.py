"""Screened direct-space comparison and massless Gaussian bubble test at J=g=1."""
from math import pi, log, sqrt
from itertools import product
import numpy as np
from scipy.special import k0
from threadpoolctl import threadpool_limits

threadpool_limits(limits=1)


def columns(eps, cutoff):
    for x, y in product(range(cutoff+1), repeat=2):
        if x or y:
            r = sqrt(x*x+y*y)
            w = sum(4*pi*j*j*k0(r*sqrt(4*pi*pi*j*j+eps*eps))
                    for j in range(1, cutoff+1))
            yield x, y, w * (2 if x else 1) * (2 if y else 1)


def transverse(q, p, eps):
    diff = 2*np.sin(q/2)**2 + 2*np.sin(p/2)**2
    return diff - sum(w*(1-np.cos(x*q)*np.cos(y*p))
                      for x, y, w in columns(eps, 6))


def planes(q, p, eps, cutoff):
    for x, y in product(range(-cutoff, cutoff+1), repeat=2):
        t = np.sqrt((q+2*pi*x)**2+(p+2*pi*y)**2+eps**2)
        yield t/(2*np.tanh(t/2)), 2*np.sinh(t/2)**2


def vertical(z, modes):
    a = 2*np.sin(z/2)**2
    return a + sum(w*a/(u+a) for w, u in modes)


def direct(q, p, z, eps, n=42):
    axis = np.arange(-n, n+1, dtype=float)
    x, y, l = axis[:, None, None], axis[None, :, None], axis[None, None, :]
    r = np.sqrt(x*x+y*y+l*l)
    r[n, n, n] = 1
    s = r*eps
    w = np.exp(-s)*((1+s)*r*r-(3+3*s+s*s)*l*l)/(4*pi*r**5)
    return np.sum(w*(np.cos(q*x+p*y+z*l)-1)) + 2*sum(np.sin(a/2)**2 for a in (q, p, z))


for k in [(0.3, 0.1, 0.), (0., 0., 0.4), (1.7, -2.3, 0.7), (pi, pi, pi)]:
    q, p, z = k
    delta = transverse(q, p, .86)+vertical(z, planes(q, p, .86, 7))
    assert abs(delta-direct(q, p, z, .86)) < 1e-12
print("direct screened checks at eps=0.86: 4 passed (tolerance 1e-12)")

c0 = sum(x*x*w for x, y, w in columns(0., 12))
assert abs(c0-sum(x*x*w for x, y, w in columns(0., 6))) < 1e-14
a = (1-c0)/2
# Square Epstein sum at 2 equals 4*zeta(2)*Catalan.
catalan = 0.915965594177219015
slope = (4*pi**2*catalan/6)/(8*pi**4*a*a)
coefficient = 1/(16*pi*a**1.5)
print(f"c0={c0:.11f}  linear={slope:.9f}  logarithmic={coefficient:.9f}")


def bubble(L):
    eps = 1/L**2
    grid = np.arange(L+1)*(pi/L)
    weight = np.full(L+1, 2.)
    weight[[0, -1]] = 1.
    mult = np.outer(weight, weight)
    q, p = grid[:, None], grid[None, :]
    d = transverse(q, p, eps)
    d[0, 0] = np.inf
    plane = (mult/d**2).sum()
    d[0, 0] = 0.
    modes = list(planes(q, p, eps, 3))
    rest = sum(w*(mult/(d+vertical(z, modes))**2).sum()
               for z, w in zip(grid[1:], weight[1:]))
    return np.array([plane, rest])/(2*L)**3


print(" L       plane/L        off-plane      off-plane slope per log L")
last = None
for L in (8, 16, 32, 64, 128):
    plane, rest = bubble(L)
    val = "-" if last is None else f"{(rest-last)/log(2):.8f}"
    print(f"{L:3d}   {plane/L:.8f}      {rest:.8f}       {val}")
    if L == 128:
        assert abs((rest-last)/log(2)-coefficient) < .005
        assert abs(plane/L-slope) < .0002
    last = rest
