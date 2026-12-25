"""Check a two-end extension of the auxiliary-spin trial current.

Requires NumPy, SciPy, check_baths.py and check_auxiliary.py in one folder.
Run python check_dual.py. The inner length is n, the full length N=n+2.
All operators are represented in the orthonormal basis of Pauli words.
"""

import sys
sys.dont_write_bytecode = True

import numpy as np

from check_auxiliary import left, make_channel
from check_baths import chain


def test(spin):
    charge, scale = make_channel(spin)
    flux = -spin*np.sqrt(spin*(spin+1))/(3*scale)
    charges = {k: charge(k) for k in range(2, 7)}
    for n in range(2, 6):
        d, g, even, source, cross = chain(n)
        z, ext = charges[n], charges[n+1]
        # Local total spin times the charge, plus both outside contractions.
        y = sum(np.moveaxis(np.tensordot(left, z, axes=(1, i)), 0, i)
                for i in range(n))
        y += scale*(ext[3] + ext[..., 3])/2
        assert np.max(abs(y.imag)) < 1e-12
        y = y.real.ravel()[1:].copy()
        y[~even] = 0
        residual = d @ y - 4*flux*source
        assert np.linalg.norm(residual[g == 0]) < 1e-11
        assert abs(residual @ source) < 1e-11
        for i in range(n-1):
            assert abs(cross(i, i+1) @ y - flux) < 1e-11
        inverse = np.zeros_like(residual)
        np.divide(residual, g, out=inverse, where=g > 0)

        size = n + 2
        df, gf, evenf, _, current = chain(size)
        # Prepending and appending identity digits to a base-four index
        # multiplies it by four. Both bases omit the identity at index zero.
        idx = 4*np.arange(1, 4**n)-1
        assert np.array_equal(np.flatnonzero(gf == 0), idx)

        def embed(x):
            out = np.zeros_like(gf, dtype=float)
            out[idx] = x
            return out

        def boundary(x):
            return df @ embed(x) - embed(d @ x)

        # H is the derivation on the two new bonds. E D_full H = E H^2.
        for x in (y, inverse):
            hx = boundary(x)
            assert np.linalg.norm(hx[gf != 1]) < 1e-12
            np.testing.assert_allclose((df @ hx)[idx], -g*x/2, atol=1e-12)
            np.testing.assert_allclose(hx @ hx, x @ (g*x)/2, atol=1e-12)
        end = current(0, 1) + current(size-2, size-1)
        correction = 2*boundary(inverse)
        dual = embed(y) + 8*flux*end + correction
        assert np.linalg.norm(dual[~evenf]) < 1e-12
        assert abs(end @ correction) < 1e-12
        interior_error = np.linalg.norm((df @ dual)[idx])
        fluxes = np.array([current(i, i+1) @ dual for i in range(size-1)])
        flux_error = np.max(abs(fluxes-flux))
        a = dual @ (gf*dual)
        a_error = abs(a - (16*flux**2 + 2*(residual @ inverse)))
        assert max(interior_error, flux_error, a_error) < 1e-10
        print(f"s={spin} n={n} N={size}  F={flux:.9f}  A={a:.9f}  "
              f"interior={interior_error:.2e}  flux_err={flux_error:.2e}  "
              f"A_err={a_error:.2e}")


if __name__ == "__main__":
    for s in (1, 2, 4):
        test(s)
