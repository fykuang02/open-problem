"""Deterministic low-dimensional checks of three separate identities in the proof."""
from itertools import combinations
from math import comb, e
import numpy as np

rng = np.random.default_rng(91701)


def close(a, b):
    np.testing.assert_allclose(a, b, atol=3e-11, rtol=3e-11)


# Spin(4), highest weight (t,t). The e1+e2 root rotates the spinors,
# giving a binomial weight at polar coordinate z. The independent e1-e2
# sector is trivial in the representation but the Weyl shift still
# contributes 2*v to the T_1 readout for uniform polar coordinate v.
z, w = np.polynomial.legendre.leggauss(16)
v = z[None, :]
z = z[:, None]
weight = np.outer(w, w)/4
nweights = 0
for t in range(1, 17):
    for r in range(t + 1):
        probs = comb(t, r) * ((1 + z) / 2)**r * ((1 - z) / 2)**(t-r)
        measure = weight * (t + 1) * probs
        y, eig = (t + 2)*z+2*v, 2*r-t
        extra = (t + 2)*(1-z*z)+2*(1-v*v)
        close(measure.sum(), 1)
        close((measure*y).sum(), eig)
        close((measure*y*y).sum() - eig**2, (measure*extra).sum())
        assert 0 <= (measure*extra).sum() <= 2*(t+8)
        nweights += 1
print("Spin(4) polar integration, checked weights", nweights)


def majoranas(m):
    single = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]])]
    return [np.kron(np.kron(np.diag([(-1)**j.bit_count() for j in range(2**i)]), a),
                    np.eye(2**(m-i-1))) for i in range(m) for a in single]


def draw_state(n):
    x = rng.normal(size=(n, 3)) + 1j*rng.normal(size=(n, 3))
    return x @ x.conj().T / np.vdot(x, x).real


def moments(rho, B):
    m = (rho.shape[0]).bit_length() - 1
    C = np.einsum("eij,fji->ef", rho @ B, B)
    g = np.einsum("eii->e", rho @ B).real
    close(np.diag(C), 1)
    close((C.imag**2).sum(), 2*(2*m-2)*(g @ g))
    return g, C - np.outer(g, g)


projections = 0
for m in range(2, 6):
    n = 2**m
    c = majoranas(m)
    pairs = list(combinations(range(2*m), 2))
    B = np.stack([1j*c[a] @ c[b] for a, b in pairs])
    rho = draw_state(n)
    g, H = moments(rho, B)
    C = H.real + np.outer(g, g)
    q = sum(abs(np.trace(rho @ c[a] @ c[b] @ c[i] @ c[j]))**2
            for a, b, i, j in combinations(range(2*m), 4))
    close((C**2).sum(), len(pairs) + 6*q)
    assert q <= e*m**2
    for t in range(1, m+1):
        D = (m//t)*t*(2*t-1)
        assert m*t <= D <= 2*m*t
        # Average over placements of the first pair. Giving all second
        # pairs survival probability 1 is precisely the upper bound.
        upper = D + (6*D/len(pairs))*q
        assert upper <= 12*D
        projections += 1
    if m == 2:
        tau = draw_state(n)
        g2, H2 = moments(tau, B)
        delta, V = g-g2, H+H2
        pairs_obs = sum(np.kron(b, b) for b in B)
        pairs_total = 0.0
        left, right = H + np.outer(g, g), H2 + np.outer(g2, g2)
        for first, second, x, y, coeff in [(rho, rho, left, left, 1),
                                           (tau, tau, right, right, 1),
                                           (rho, tau, left, right, -2)]:
            st = np.kron(first, second)
            close(np.trace(st @ pairs_obs @ pairs_obs), (x*y).sum())
            pairs_total += coeff * np.trace(st @ pairs_obs)
        close(pairs_total, delta @ delta)
        print("Three two-copy observables, uncentered moment identities OK")
        A = [np.kron(b, np.eye(n)) - np.kron(np.eye(n), b) for b in B]
        obs = sum(np.kron(a, a) for a in A)
        joint = np.kron(rho, tau)
        joint = np.kron(joint, joint)
        mean = np.trace(joint @ obs)
        var = np.trace(joint @ obs @ obs) - mean**2
        close(mean, delta @ delta)
        close(var, 2*delta @ V @ delta + (V*V).sum())
        print("Joint observable, dimension", len(obs), "variance identity OK")
print("Fourth moments and projected bounds", projections)
assert 256*4*528/10**10 < 1/3
assert 8*200/10**5 + 4*40000/10**10 < 0.02
assert (1-0.98/72)**256 < 1/3
print("Test error constants OK")
