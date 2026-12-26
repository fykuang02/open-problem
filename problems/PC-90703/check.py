"""Independent checks on the fourth coefficient and the exact spin identities."""
from itertools import product
import numpy as np


def lattice(d):
    vertices = list(product((-1, 0, 1), repeat=d))
    rank = {x: i for i, x in enumerate(vertices)}
    rows = []
    for x, i in rank.items():
        for k in range(d):
            for step in [-1, 1]:
                y = list(x)
                y[k] += step
                j = rank.get(tuple(y))
                if j is not None and i > j:
                    continue
                r = np.zeros(len(vertices))
                r[i] = 1
                if j is not None:
                    r[j] = -1
                rows.append(r)
    D = np.array(rows)
    return D, np.linalg.inv(D.T @ D), rank[(0,)*d]


def fourth(D, G, o):
    A = G @ G
    diff = D @ G
    v = (diff**2).sum(axis=1)
    wt = diff[:, o] * (D @ A[:, o])
    assert wt.min() >= -1e-14 and abs(wt.sum()-A[o, o]) < 1e-13
    return A[o, o]**2/8 - v @ wt/2


D, G, o = lattice(1)
# Gaussian quadrature on the Cartesian tangent coordinate, not the angle.
node, weight = np.polynomial.hermite_e.hermegauss(3)
weight /= weight.sum()
quad = 0.
for js in product(range(3), repeat=6):
    X, Y = node[list(js)].reshape(2, 3)
    a = G @ Y
    b = -G @ (X*a)
    c = -G @ (X*b + a*(D.T @ (D @ (a*a)))/2)
    quad -= np.prod(weight[list(js)])*(b[o]**2/2 + a[o]*c[o] + a[o]**4/8)
assert abs(quad-fourth(D, G, o)) < 1e-12
print('three sites, Cartesian quadrature and angle formula %.9f %.9f' %
      (quad, fourth(D, G, o)))

D, G, o = lattice(5)
N = G.shape[0]
L = D.T @ D
print('5D, side 3, quadratic and quartic coefficients %.10f %.10f' %
      (-G[o] @ G[o]/2, fourth(D, G, o)))
rng = np.random.default_rng(7049)
theta = rng.normal(size=N)*.07
s = np.stack([np.cos(theta), np.sin(theta)], axis=1)
P = np.eye(2)[None] - s[:, :, None]*s[:, None, :]
e = np.array([1., 0.])
grad = L @ (s-e)
# A nonconstant stationary configuration with a manufactured field.
z = grad + rng.normal(size=(N, 1))*.04*s
h = G @ z
u = s-e-np.einsum('nij,nj->ni', P, h)
q = (grad*s).sum(axis=1)
V = (z*s).sum(axis=1)-q
res = grad-np.einsum('nij,nj->ni', P, z)-q[:, None]*s
assert np.max(np.abs(res)) < 1e-12
# Compute the product-rule remainder by collecting individual edges.
R = q[:, None]*s
for row in D:
    indices = np.flatnonzero(row)
    if indices.size == 2:
        i, j = indices
        R[i] += (P[i]-P[j]) @ h[j]
        R[j] += (P[j]-P[i]) @ h[i]
# L(P h) = P Lh + sum_j (P_i-P_j) h_j.
assert np.max(np.abs(L @ u-(2*q[:, None]*s-R))) < 1e-12
tau = rng.normal(size=(N, 2))
tau /= np.linalg.norm(tau, axis=1, keepdims=True)
energy = lambda t: np.sum((D @ (t-e))**2)/2 - np.sum(z*t)
cost = np.sum((D @ (tau-s))**2)/2 + V @ ((tau-s)**2).sum(axis=1)/2
assert abs(energy(tau)-energy(s)-cost) < 1e-10
print('5D stationarity, product rule and global comparison passed')
