"""Small independent algebraic checks. No finite-chain DC estimate."""
import numpy as np
from itertools import product
from collections import defaultdict

rng = np.random.default_rng(8839)
for n in (5, 8, 21):
    m = rng.uniform(0.8, 1.2, n)
    w = m ** (-0.5)
    A = 3 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    D = w[:, None] * A * w
    lam, U = np.linalg.eigh(D)
    X = np.diag(np.arange(n))
    B = X - (U * np.diag(U.T @ X @ U)) @ U.T
    C = (D @ B + B @ D) / 2
    assert np.max(np.abs(D @ B - B @ D - D @ X + X @ D)) < 1e-11
    q, v = rng.normal(size=(2, n))
    x, vel = w*q, w*v
    J = 0.5 * (x[:-1] @ vel[1:] - x[1:] @ vel[:-1])
    beta = 0.17
    h = q**3 / m**2
    dF = q @ C @ v - v @ B @ (D @ q + beta * h)
    assert abs(J - dF - beta * v @ B @ h) < 1e-11
    # Independent frequency sum for the harmonic current autocorrelation.
    K = U.T @ (D @ X - X @ D) @ U / 2
    om = lam**0.5
    coeff = 0.
    for a in range(n):
        for b in range(a):
            s, t = om[a], om[b]
            coeff += K[a, b]**2 / 2 * (
                ((1/s + 1/t)/(s-t))**2 + ((1/s - 1/t)/(s+t))**2)
    Taylor = np.trace(B@B + np.linalg.matrix_power(np.linalg.solve(D, C), 2))/2
    assert abs(coeff-Taylor) < 1e-9
    print("N", n, "harmonic Abel slope per site %.7f" % (coeff / n))
    if n != 5:
        continue
    # F and R oscillator polynomials in z = (Q - i V/Omega)/2 and its conjugate.
    # Coordinate Q = z + conj(z), velocity V = i Omega (z - conj(z)).
    Q = np.hstack([U, U])
    V = np.hstack([1j * U * om, -1j * U * om])
    F = (V.T @ B @ V + Q.T @ C @ Q)/2
    R = np.einsum("ia,ib,ic,id,i->abcd", B@V, Q, Q, Q, 1/m**2)
    for name, tensor in [("F", F), ("R", R)]:
        terms = defaultdict(complex)
        for ix in product(range(2*n), repeat=tensor.ndim):
            if abs(sum((1 if j<n else -1)*om[j % n] for j in ix)) < 1e-10:
                terms[tuple(sorted(ix))] += tensor[ix]
        assert max(map(abs, terms.values())) < 1e-11
        print(name, len(terms), "zero-frequency monomials cancel")
print("PASS")
