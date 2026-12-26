"""Deleted-edge interlacing, plaquette energies and independent disk integrals."""
from itertools import combinations, product
from math import pi, sqrt
import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import brentq
from threadpoolctl import threadpool_limits

threadpool_limits(limits=1)
L = 4
n = L*L
adj = np.zeros((n, n))
for i in range(n):
    for j in (i//L*L+(i+1) % L, (i+L) % n):
        adj[i, j] = adj[j, i] = 1
base = eigvalsh(4*np.eye(n)-adj)
cases = 0
for m in (1, 2, 3):
    for down in combinations(range(n), m):
        keep = sorted(set(range(n))-set(down))
        sub = adj[np.ix_(keep, keep)]
        boundary = adj[np.ix_(keep, down)].sum(axis=1)
        lap = np.diag(sub.sum(axis=1))-sub
        assert np.array_equal(lap-4*np.eye(len(keep)), -sub-np.diag(boundary))
        assert min(eigvalsh(lap)[3*m:]-base[:n-4*m]) >= -1e-11
        cases += 1
print(f"boundary charge and interlacing on 4x4: {cases} down sets")

# Exactly four electrons on the open square. Enumerate the full spinful basis.
states = [sum(1 << i for i in s) for s in combinations(range(8), 4)]
idx = {x: i for i, x in enumerate(states)}
D = np.array([((v & 15) & (v >> 4)).bit_count() for v in states])
T = np.zeros((len(states), len(states)))
for x in states:
    for i, sp, sign in product(range(4), (0, 4), (-1, 1)):
        j = (i+sign) % 4+sp
        i += sp
        if (x >> i) & 1 and not ((x >> j) & 1):
            y = x ^ (1 << i) ^ (1 << j)
            count = sum((x >> l) & 1 for l in range(min(i, j)+1, max(i, j)))
            T[idx[y], idx[x]] = -(-1)**count
assert np.array_equal(T, T.T)
singles = D == 0
T1 = T[np.ix_(D == 1, singles)]
coefficient = eigvalsh(T1.T@T1)[-1]
assert abs(coefficient-12) < 1e-11
residuals = []
for U in (24., 48., 96.):
    energy = eigvalsh(T+U*np.diag(D))[0]
    residuals.append((energy+coefficient/U)*U**3)
print("plaquette U^3 times corrected energy", " ".join(f"{v:.4f}" for v in residuals))
assert max(residuals) < 200 and min(residuals) > 1

# Integrate the band disk without series expansion, with A=1 for this test.
x, w = np.polynomial.legendre.leggauss(40)
r, phi = (x[:, None]+1)/2, pi*(x[None, :]+1)
weight = w[:, None]*w[None, :]/4


def disk(E):
    s = E*r
    det = ((1-s*np.cos(phi)**2/4)*(1-s*np.sin(phi)**2/4))**-.5
    dens = E*weight*det/(4*pi)
    return np.sum(dens), np.sum((E-s)*dens)


a = sqrt(2/pi)
third = 31*pi*pi*a**3/576
print(f"reference third coefficient {third:.8f}")
for U in (1e3, 1e4, 1e5, 1e6):
    E = brentq(lambda e: disk(e)[1]-4/U, 0, 1, xtol=1e-16)
    scaled = (disk(E)[0]-a/sqrt(U)-1/(3*U))*U**1.5
    assert abs(scaled-third) < 1/sqrt(U)
    print(f"U={U:7.0f} disk third coefficient {scaled:.8f}")
