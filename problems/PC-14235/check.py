"""Zero-mode-free Lieb-Liniger descendant tests. Requires NumPy."""
from fractions import Fraction
from itertools import product

import numpy as np


ends = np.array([-3., -1., 1., 4.])
sig = np.array([-1, 1, -1, 1])
moves = [(0, -1.5, 0.5), (3, -0.5, 2.5)]
c = 1.7


def kernels(q):
    x = q[:, None] - q
    y = c / np.pi / (c*c + x*x)
    t = x / (c*c + x*x)
    return (np.arctan(x/c) / np.pi, y, -2*t*y,
            y*(8*t*t-2/(c*c + x*x)))


def roots(p, w):
    q = 0.55*p
    for step in range(30):
        f, k, kp, kpp = kernels(q)
        d = 1 + k @ w
        jac = np.diag(d) - k*w
        err = q + f @ w - p
        if np.max(np.abs(err)) < 2e-14:
            return q, d, jac, k, kp, kpp
        q -= np.linalg.solve(jac, err)
    raise RuntimeError("Bethe iteration failed")


def dress(order):
    y, z = np.polynomial.legendre.leggauss(order)
    parts = [((a+b)/2+y*(b-a)/2, z*(b-a)/2) for a, b in ends.reshape(-1, 2)]
    p = np.concatenate([ends] + [a for a, b in parts])
    w = np.concatenate([np.zeros(4)] + [b for a, b in parts])
    q, d, jac, k, kp, kpp = roots(p, w)
    v = np.linalg.solve(jac, q)
    dv = v[:, None] - v
    qp = 1/d
    qpp = -qp**3 * (kp @ w)
    b = 1-(kp*dv) @ w
    vp = qp**2*b
    vpp = 2*qp*qpp*b-qp**2*(qp*((kpp*dv) @ w)+vp*(kp @ w))
    C = np.zeros((4, 4))
    for i in range(4):
        H = qp[i]*np.linalg.solve(jac, k[:, i])
        rhs = H - (kp*dv*(H[:, None]-H)) @ w
        rhs += qp[i]*kp[:, i]*dv[:, i]+k[:, i]*vp[i]
        C[:, i] = np.linalg.solve(jac, rhs)[:4]
    assert np.allclose(C, C.T, atol=2e-14, rtol=0)
    assert min(vp) > 0
    return v[:4], vp[:4], vpp[:4], C


def coeffs(data, edits):
    v, vp, vpp, C = data
    N, U, V = np.zeros((3, 4))
    for i, r, s in edits:
        N[i] += s-r
        U[i] += s**2-r**2
        V[i] += s**3-r**3
    W = C * sig * sig[:, None]
    return np.array([(sig*v) @ N, vp @ U/2,
                     (sig*vpp) @ V/6 + N @ W @ (N - 1/12)/2])


def energy(n, edits):
    p = np.concatenate([np.arange(n*a, n*b) + 0.5
                        for a, b in ends.reshape(-1, 2)])
    for i, r, s in edits:
        old = n*ends[i] + sig[i]*r
        new = n*ends[i] + sig[i]*s
        assert (p == old).sum() == 1 and new not in p
        p[p == old] = new
    q = roots(p/n, np.full_like(p, 1/n))[0]
    return np.sum(q.astype(np.longdouble)**2)/2


def fermions(R):
    # Twice-mode labels. A configuration of level <= R fits in this window.
    def subsets():
        for mask in product([0, 1], repeat=R):
            yield [2*i+1 for i, bit in enumerate(mask) if bit]
    sea = set(range(1-2*R, 0, 2))
    count = 0
    for holes, particles in product(subsets(), repeat=2):
        if len(holes) != len(particles):
            continue
        N = (sum(holes) + sum(particles))//2
        if N > R:
            continue
        V = Fraction(sum(r**3 for r in holes + particles), 8)
        occ = (sea-{-r for r in holes}) | set(particles)
        D = 2*sum(((r-s)//2)**2 for r in occ
                  for s in range(1-2*R, r, 2) if s not in occ)
        assert Fraction(D, 2) - V/3 + Fraction(N, 12) == N**2
        count += 1
    print("exact diagonal identity, configurations", count)
    assert count == 45


def main():
    fermions(7)
    data = dress(48)
    for a, b in zip(data, dress(32)):
        assert np.max(abs(a-b)) < 1e-11
    a, b, d = coeffs(data, moves)
    mixed = sig[0]*sig[3]*6*data[3][0, 3]
    print("v, v', v'', Cii at edges")
    for row in zip(*data[:3], data[3].diagonal()):
        print(" ".join("%+.7f" % x for x in row))
    print("prediction, h through h^3", "%.7f %.7f %.7f" % (a, b, d))
    print("mixed h^3", "%.7f" % mixed)
    print("n   residual / h^3    mixed / h^3")
    errors = []
    for n in (8, 16, 32, 64):
        e0, e1, e2, e12 = [energy(n, edits) for edits in
                            ([], moves[:1], moves[1:], moves)]
        x = ((e12 - e0)*n - a - b/n)*n*n
        y = (e12 - e1 - e2 + e0)*n**3
        print("%2d  %+.5f            %+.5f" % (n, x, y))
        errors.append((abs(x-d), abs(y-mixed)))
    for err in np.array(errors).T:
        assert np.all(err[1:] < 0.7*err[:-1])
        assert err[-1] < 0.01


if __name__ == "__main__":
    main()
