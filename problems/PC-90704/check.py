"""Two interior adjacent sites, three boundary bonds each, wired to one root."""
from itertools import combinations, product
from math import pi
import numpy as np
from scipy.spatial import ConvexHull
from threadpoolctl import threadpool_limits

threadpool_limits(limits=1)
D = np.array([[1, 1, 1, 1, 0, 0, 0], [0, 0, 0, -1, 1, 1, 1]], dtype=float)
A = D@D.T
G = np.linalg.inv(A)
w = G[0]@D

# Integrate the polygon in height coordinates directly from the lattice
# comparison inequalities, including neighboring non-binary integer shifts.
shifts = np.array([v for v in product(range(-3, 4), repeat=2) if any(v)])
H = shifts@A
rhs = (H*shifts).sum(1)/2
corners = []
for i, j in combinations(range(len(H)), 2):
    U = H[[i, j]]
    if abs(np.linalg.det(U)) < .5:
        continue
    v = np.linalg.solve(U, rhs[[i, j]])
    if np.all(H@v <= rhs+1e-10):
        corners.append(v)
corners = np.array(corners)
cycle = corners[ConvexHull(corners).vertices]
area = moment = 0
for v, u in zip(cycle, np.roll(cycle, -1, axis=0)):
    mass = abs(np.linalg.det([v, u]))/2
    area += mass
    moment += mass*(v[0]**2+u[0]**2+v[0]*u[0])/6
assert abs(area-1) < 1e-12
print(f"polygon vertices={len(cycle)} area={area:.8f} center second moment={moment:.10f}")

costs = np.array([[2**i for i in range(7)], [(-3)**(6-i) for i in range(7)]])
records = []
for t in combinations(range(7), 2):
    tree = list(t)
    if abs(np.linalg.det(D[:, tree])) < .5:
        continue
    other = sorted(set(range(7))-set(tree))
    b = np.eye(7)[other]
    b[:, tree] = -np.linalg.solve(D[:, tree], D[:, other]).T
    assert np.max(abs(b @ D.T)) < 1e-12
    reduced = costs@b.T
    assert np.min(abs(reduced)) >= 1
    fixed = (np.sign(reduced)@w[other])**2/4
    normalized = b/np.linalg.norm(b, axis=1)[:, None]
    angles = normalized@normalized.T
    np.fill_diagonal(angles, 1.)
    averaged = w[other]@np.arcsin(angles)@w[other]/(2*pi)
    records.append([np.sum(w[tree]**2)/12, *fixed, averaged])
tree, *rest = np.mean(records, axis=0)
assert len(records) == round(np.linalg.det(A))
assert G[0, 0]/48 <= tree <= G[0, 0]/12
assert all(abs(value+tree-moment) < 1e-12 for value in rest)
print(f"trees={len(records)} within={tree:.10f} between={rest[-1]:.10f} both fixed costs agree")

# Direct lattice sums and a midpoint quadrature over the two disorder phases.
N = 112
line = (np.arange(N)+.5)/N-.5
grid = np.array(list(product(line, repeat=2)))
offsets = np.array(list(product(range(-6, 7), repeat=2)))
pts = grid[:, None, :]+offsets
energy = (pts@A*pts).sum(axis=-1)
for beta in (.8, 2., 5.):
    p = np.exp(-beta*energy)
    p /= p.sum(1, keepdims=True)
    mean = (pts*p[:, :, None]).sum(1)
    cov = np.einsum("ij,ija,ijb->ab", p, pts, pts)/len(p)-mean.T@mean/len(p)
    assert np.max(np.abs(cov-G/(2*beta))) < 1e-8
    print(f"beta={beta:.1f} thermal={cov[0,0]:.8f} disorder={np.mean(mean[:,0]**2):.8f}")
