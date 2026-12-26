"""Exterior-pair injectivity and curvature of a one-pair block."""
import os
for x in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[x] = "1"
from itertools import combinations
import numpy as np
from scipy.linalg import eigvalsh, svdvals


def words(n, k):
    return list(combinations(range(n), k))


def wedge(lam, s):
    n = len(lam)
    src, dst = words(n, s), words(n, s+1)
    index = {w: j for j, w in enumerate(dst)}
    R = np.zeros((len(dst)**2, len(src)**2))
    for i, p in enumerate(src):
        for j, h in enumerate(src):
            for k, value in enumerate(lam):
                if k in p or k in h:
                    continue
                a, b = tuple(sorted((*p, k))), tuple(sorted((*h, k)))
                sign = (-1)**(a.index(k)+b.index(k))
                R[index[a]*len(dst)+index[b], i*len(src)+j] += sign*value
    return R


for s in (1, 2):
    n = 2*s+1
    coeff = np.linspace(.8, 1.3, n)
    A = wedge(np.ones(n), s)
    B = wedge(np.ones(n), s-1)
    assert np.allclose(A.T@A-B@B.T, (n-2*s)*np.eye(A.shape[1]))
    sigma = min(svdvals(wedge(coeff, s)))
    assert sigma > 0
    failed = wedge(np.r_[1., np.zeros(n-1)], s)
    assert min(svdvals(failed)) < 1.e-12
    print("sector", s, "full active rank minimum singular value %.8f" % sigma)

# A symmetric finite momentum sample with a short-range smooth Fourier profile.
grid = np.array(list(np.ndindex((5, 5, 5))))-2
k2 = np.sum(grid**2, axis=1)
holes = grid[k2 <= 1]
particles = grid[(k2 >= 2) & (k2 <= 3)]
p = np.repeat(particles, len(holes), axis=0)
q = np.tile(holes, (len(particles), 1))
r = p-q
M = 1.8
T = (np.sum(p*p-q*q, axis=1)+np.sum(r*r, axis=1)/M)/2
D = r[:, 0]
V = lambda a: -np.exp(-np.sum(a*a, axis=-1)*.35)/8
block = lambda a: V(a[:, None]-a[None, :])
B = np.kron(block(particles), np.eye(len(holes)))-np.kron(np.eye(len(particles)), block(holes))
f = V(r)
coef = 2/M**2*np.sum(f*f*D**2/T**3)
print("Born inverse-mass loss coefficient %.9f" % coef)
for lam in (.3, .1, .03, .01):
    Q = np.diag(T)+lam*B
    H = np.zeros((len(T)+1, len(T)+1))
    H[1:, 1:] = Q
    H[0, 1:] = H[1:, 0] = lam*f

    def shift(x):
        return eigvalsh(H-np.diag(np.r_[0., D])*x/M, subset_by_index=[0, 0])[0]

    delta = -shift(0.)
    G = np.linalg.inv(Q+delta*np.eye(len(T)))
    F = G@f
    exact = 2/M**2*((D*F)@G@(D*F))/(1+lam*lam*F@F)
    h = .001
    numeric = -(shift(h)+shift(-h)+2*delta)/(lam*lam*h*h)
    print("lambda %.3f Schur %.8f direct %.8f" % (lam, exact, numeric))
    assert abs(exact-numeric) < 3.e-5
assert abs(exact-coef) < .01*coef
