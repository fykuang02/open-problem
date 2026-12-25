"""Small exact-size tests of the tracial end-current trial, using floating point.

Letters 0,1,2,3 denote the identity and the three Pauli matrices.
Requires NumPy, SciPy and check_baths.py from the same folder.
"""

import sys
sys.dont_write_bytecode = True

import numpy as np

from check_baths import chain

pauli = np.array([np.eye(2), [[0, 1], [1, 0]],
                  [[0, -1j], [1j, 0]], np.diag([1, -1])])
left = np.einsum("aij,jk,bki->ab", pauli, pauli[3], pauli) / 4


def make_channel(s):
    n = 2*s + 1
    m = np.arange(s, -s-1, -1)
    up = np.diag(np.sqrt(s*(s+1) - m[1:]*(m[1:]+1)), 1)
    t = np.array([(up + up.T)/2, (up - up.T)/(2j), np.diag(m)])
    d = s*s + (s+0.5)**2
    dot = sum(np.kron(p, a) for p, a in zip(pauli[1:], t))
    lax = ((s + 0.5j)*np.eye(2*n) + 1j*dot)/np.sqrt(d)
    np.testing.assert_allclose(lax.conj().T @ lax, np.eye(2*n), atol=1e-13)

    def emit(x):
        y = lax.conj().T @ np.kron(np.eye(2), x) @ lax
        return np.einsum("aij,jrik->ark", pauli, y.reshape(2, n, 2, n)) / 2

    # Independently project each channel onto all the Casimir eigenspaces.
    cas = sum(np.linalg.matrix_power(np.kron(a, np.eye(n)) -
              np.kron(np.eye(n), a.T), 2) for a in t)
    vals, vecs = np.linalg.eigh(cas)
    groups = [vecs[:, np.isclose(vals, k*(k+1), atol=1e-10)] for k in range(n)]
    for k in range(1, n):
        assert groups[k].shape[1] == 2*k + 1
        out = emit(groups[k][:, 0].reshape(n, n)).reshape(4, n*n)
        p = np.array([np.linalg.norm(out @ basis.conj())**2 for basis in groups])
        down = (k+1)**2 * k * (n*n - k*k) / (4*(2*k+1)*d*d)
        up = k*k * (k+1) * (n*n - (k+1)**2) / (4*(2*k+1)*d*d)
        target = np.zeros(n)
        target[k-1:k+1] = down, 1-down-up
        if k+1 < n:
            target[k+1] = up
        np.testing.assert_allclose(p, target, atol=1e-12)

    def charge(size):
        # Start each nonempty word at its first nonidentity letter.
        paths = np.zeros((1, n, n), dtype=complex)
        for _ in range(size):
            prev = len(paths)
            paths = np.array([emit(x) for x in paths]).reshape(prev*4, n, n)
            paths[1:4] = t / np.sqrt(s*(s+1))
        values = np.trace(paths, axis1=1, axis2=2) / n
        assert np.max(abs(values.imag)) < 1e-12
        return values.real.reshape((4,)*size)

    return charge, d


def run(s):
    charge, d = make_channel(s)
    t = s*(s+1)
    zz = [None] + [charge(n) for n in range(1, 8)]
    for n in range(2, 7):
        z, ext = zz[n], zz[n+1]
        diff, hits, even, _, cross = chain(n)
        dz = diff @ z.ravel()[1:]
        rhs = np.zeros_like(z)
        rhs[0] += zz[n-1]
        rhs[..., 0] -= zz[n-1]
        np.testing.assert_allclose(dz, s/d*rhs.ravel()[1:], atol=1e-12)
        if n >= 3:
            z3 = -2*np.sqrt(t)*s/(3*d*d)*(1-1/d)**(n-3)
            for mid in range(1, n-1):
                labels = [1] + [0]*(n-2) + [3]
                labels[mid] = 2
                np.testing.assert_allclose(z[tuple(labels)], z3, atol=1e-12)
        y = sum(np.moveaxis(np.tensordot(left, z, axes=(1, i)), 0, i)
                for i in range(n))
        # Closed expression for both infinite extensions, including factor 1/2.
        y += (d/2)*(ext[3] + ext[..., 3])
        assert np.max(abs(y.imag)) < 1e-12
        y = y.real.ravel()[1:].copy()
        y[~even] = 0
        dy = diff @ y
        interior = np.linalg.norm(dy[hits == 0])
        flux = np.array([cross(i, i+1) @ y for i in range(n-1)])
        maxerr = np.max(abs(flux + np.sqrt(t)*s/(3*d)))
        assert interior < 1e-11 and maxerr < 1e-11
        print(f"s={s} N={n}  flux={flux[0]:.10f}  max_flux_error={maxerr:.2e}  "
              f"interior_residual={interior:.2e}")


if __name__ == "__main__":
    for spin in (1, 2, 4):
        run(spin)
