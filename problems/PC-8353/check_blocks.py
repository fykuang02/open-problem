"""Exact 64-state checks of the two six-spin blocks. Requires NumPy.

All entries are Python integers in the ordered basis (1,v,v^2,v^3),
v=2 sin(beta)>0, v^2=2 sqrt(3), v^4=12. Arrays use object dtype.
Denominators are cleared before each comparison.
"""

import numpy as np


def constant(a):
    a = np.asarray(a, dtype=object)
    z = np.zeros_like(a)
    return np.stack((a, z, z, z))


def product(a, b, matrix=False):
    terms = [0] * 4
    for i in range(4):
        for j in range(4):
            value = a[i] @ b[j] if matrix else a[i] * b[j]
            terms[(i + j) % 4] += (12 if i + j >= 4 else 1) * value
    return np.stack(terms)


def active(sign, branch):
    """12 times the eight-dimensional F for angle sign*2pi/3 + branch*beta."""
    f = constant(12 * np.eye(8, dtype=object))
    for ids in ((4, 2, 1), (3, 5, 6)):
        for i, a in enumerate(ids):
            for j, b in enumerate(ids):
                z = (sign + i + j) % 3
                k = (2, -1, -1)[z]  # 2 cos(z*2pi/3)
                l = (0, 1, -1)[z]   # 2 sin(z*2pi/3) / sqrt(3)
                f[:, a, b] = (4 - 2*k, 0, k, -branch*l)
    return f


def block(sign):
    """72 times R. Auxiliary P0 is symmetrization, P1 the 45 singlet."""
    eye = np.eye(8, dtype=object)
    p0 = eye * 6
    for ids in ((4, 2, 1), (3, 5, 6)):
        p0[np.ix_(ids, ids)] = 2
    swap = [(i & 1) + ((i & 2) << 1) + ((i & 4) >> 1) for i in range(8)]
    p1 = 3 * (eye - eye[swap, :])
    p2 = 6 * eye - p0 - p1
    return (constant(np.kron(12*eye, p0))
            + np.kron(active(sign, 1), p1) + np.kron(active(sign, -1), p2))


def check(sign):
    den = 72
    r = block(sign)
    assert np.array_equal(r, r.transpose(0, 2, 1))
    assert np.array_equal(product(r, r, True), constant(den**2 * np.eye(64, dtype=object)))
    bits = np.array([[int(x) for x in format(i, '06b')] for i in range(64)], dtype=object).T
    spin = 2*bits-1
    raising = np.zeros((64, 64), dtype=object)
    for i in range(64):
        for j in range(6):
            if not (i & (1 << j)):
                raising[i + (1 << j), i] = 1
    assert np.array_equal(r @ raising, raising @ r)
    left = spin[2]
    right = spin.sum(axis=0)-left
    classes = np.array([((left == s) & (right == m)).astype(object)
                        for s in (-1, 1) for m in range(-5, 6, 2)])
    # At an arbitrary time the transition matrix is cos^2 times the identity
    # plus sin^2 times the entrywise square of R. Hence these coefficient
    # comparisons verify all endpoint probabilities and all site-pair curves.
    squared = product(r, r)
    joint = classes @ squared @ classes.T
    sites = spin @ squared @ spin.T
    mismatch = (left[:, None] != left[None, :]).astype(object)
    x = product(r*left[None, None, :], r, True)-constant(den**2*np.diag(left))
    weights = product(x, x)
    norm = weights.sum(axis=(1, 2))
    off = (weights*mismatch).sum(axis=(1, 2))
    assert np.array_equal(12*norm, constant(2*4*64*den**4))
    p6 = np.array((2, 0, 0, 0) if sign < 0 else (5, 0, -1, 0), dtype=object)
    assert np.array_equal(6*off, norm[0]*p6)
    # Actual three readings at times 0, pi, 2pi for unit frequency.
    # The middle projection is retained inside each amplitude before squaring.
    total = 0
    for outcome in (-1, 1):
        path = product(r*(left == outcome)[None, None, :], r, True)
        total += (product(path, path)*mismatch).sum(axis=(1, 2))
    assert np.array_equal(18*total, (64*den**4)*p6)  # W(pi,pi)=p/3
    print("sign", sign, "K=1/12, 6p =", tuple(p6), "W(pi,pi)=p/3")
    return joint, sites


if __name__ == "__main__":
    a, b = check(-1), check(1)
    assert np.array_equal(a[0], b[0])
    assert np.array_equal(a[1], b[1])
    print("PASS: 12 x 12 joint endpoint classes, 6 x 6 site-pair curves")
