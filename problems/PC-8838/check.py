"""Finite identities for the four parts of the random-mass argument."""
from collections import defaultdict
from itertools import product
import numpy as np
from scipy.linalg import eigh
from numpy.polynomial.polynomial import polyval

rng = np.random.default_rng(8838)
b = 1.13
N = 43
m = rng.uniform(.6, 1.4, N)


def solve(mass):
    n = len(mass)
    K = (2+b)*np.eye(n)-np.eye(n, k=1)-np.eye(n, k=-1)
    A = K/np.sqrt(np.outer(mass, mass))
    lam, E = eigh(A)
    return lam, E, A


lam, E, A = solve(m)
i = 15
dm = np.eye(N)[i]*1.e-5
der = (np.sqrt(solve(m+dm)[0])-np.sqrt(solve(m-dm)[0]))/(2.e-5)
err = np.max(np.abs(der + np.sqrt(lam)*E[i]**2/(2*m[i])))
assert err < 1.e-7
for y in np.arange(1., 11., .1):
    cnt = (lam < y).sum()
    assert abs(cnt-(solve(m+1.e4*dm)[0] < y).sum()) <= 1
print('mass derivative and interlacing', 'max derivative error < 1e-7')

# Extract the top product coefficient via tensor finite differences on {-1,0,1}.
L = np.array([.7, 1.4, 2.1, 3.])
seed = np.array([.5, -.25, .75, -.5])
eps = np.array([1, -1, -1, 1])
for t in range(4):
    coeff = 0.
    for masses in product((-1, 0, 1), repeat=t):
        w, prev = seed.copy(), np.ones_like(seed)
        for a in masses:
            prev, w = w, (2+b-L*a)*w-prev
        coeff += np.prod([.5 if a else -1 for a in masses]) * (eps @ (w*w))
    assert np.isclose(coeff, (L**(2*t)) @ (eps*seed**2), rtol=1e-11)
    print('recurrence degree', 2*t, 'coefficient', round(coeff, 7))

# Independent sparse polynomial normal form, to second order.
n = 6
freq = np.sqrt([2., 3., 5., 7., 11., 13.])
zero = (0,)*(2*n)


def unit(j):
    e = list(zero)
    e[j] = 1
    return tuple(e)


def add(*args):
    ans = defaultdict(complex)
    for scale, poly in args:
        for mono, coeff in poly.items():
            ans[mono] += scale*coeff
    return {k: c for k, c in ans.items() if abs(c) > 1.e-13}


def mul(A, B):
    ans = defaultdict(complex)
    for a, u in A.items():
        for b, v in B.items():
            ans[tuple(x+y for x, y in zip(a, b))] += u*v
    return ans


def bracket(A, B):
    ans = defaultdict(complex)
    for a, u in A.items():
        for b, v in B.items():
            for i in range(n):
                w = a[i]*b[i+n]-a[i+n]*b[i]
                if not w:
                    continue
                e = [x+y for x, y in zip(a, b)]
                e[i] -= 1
                e[i+n] -= 1
                ans[tuple(e)] -= 1j*w*u*v
    return ans


def generator(V):
    G = {}
    for a, u in V.items():
        if not (a[2]+a[3]+a[2+n]+a[3+n]):
            continue
        if a[:n] == a[n:]:
            continue
        G[a] = 1j*u/np.dot(freq, np.array(a[:n])-a[n:])
    return G


def left(A):
    return {a: u for a, u in A.items() if not any(a[3:n]+a[n+3:])}


H = {}
V = {}
for i, w in enumerate(freq):
    H.update(mul({unit(i): w}, {unit(i+n): 1}))
    if i == n-1:
        continue
    field = {unit(i+j): .25 for j in [0, 1, n, n+1]}
    square = mul(field, field)
    V = add((1, V), (1, mul(square, square)))

g1 = generator(V)
u1 = bracket(H, g1)
A1 = add((1, V), (1, u1))
C2 = add((1, bracket(V, g1)), (.5, bracket(u1, g1)))
g2 = generator(C2)
A2 = add((1, C2), (1, bracket(H, g2)))
I0 = left(H)
I1 = add((1, left(A1)), (-1, bracket(I0, g1)))
I2 = add((1, left(A2)), (-1, bracket(left(A1), g1)),
         (.5, bracket(bracket(I0, g1), g1)), (-1, bracket(I0, g2)))
for j, A_, B_ in ((1, I1, I0), (2, I2, I1)):
    res = add((1, bracket(A_, H)), (1, bracket(B_, V)))
    assert max(map(abs, res.values()), default=0.) < 1.e-10
    print('cut integral order', j, 'monomials', len(A_), 'residual coefficients < 1e-10')
assert max(map(abs, bracket(I2, V).values())) > 1.e-5

# Positive polynomial filter in site and mode coordinates.
u, v = rng.normal(size=(2, N))
pol = np.array([1., -.3, .03, -.001])
modal = .5*(polyval(lam, pol)**2 @ ((E.T@v)**2 + lam*(E.T@u)**2))


def filter_vector(A, x):
    return sum(c*(np.linalg.matrix_power(A, k)@x) for k, c in enumerate(pol))


y = filter_vector(A, u)/np.sqrt(m)
z = filter_vector(A, v)
site = .5*(z@z+b*(y@y)+np.sum(np.diff(np.r_[0., y, 0.])**2))
assert abs(site-modal) < 1.e-10
s = slice(6, 36)
d = len(pol)-1
for x in [u, v]:
    global_ = filter_vector(A, x)[s]
    local = filter_vector(solve(m[s])[2], x[s])
    assert np.allclose(global_[d:-d], local[d:-d], rtol=0., atol=1.e-12)
print('positive filtered energy', round(site, 7), 'core restriction verified')
