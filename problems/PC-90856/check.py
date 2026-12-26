"""Exact-sector test on a disordered interacting three-by-three torus."""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

L, U, W, beta = 3, 3.1, 4.3, 1.7
V = L*L
I = np.eye(V)
two = lambda a: np.kron(a, I)+np.kron(I, a)
pot = W*np.random.default_rng(90856).uniform(-.5, .5, V)
h = np.diag(pot)
K = np.zeros_like(h)
J = [np.zeros_like(h, dtype=complex) for _ in range(L)]
for x in range(L):
    for y in range(L):
        src = x*L+y
        for axis, dst in enumerate((((x+1) % L)*L+y, x*L+(y+1) % L)):
            h[src, dst] = h[dst, src] = -1.
            if axis == 0:
                K[src, dst] = K[dst, src] = 1.
                J[x][dst, src] = 1j
                J[x][src, dst] = -1j
H = two(h)+U*np.diag(I.ravel())
E, R = np.linalg.eigh(H)
p = np.exp(-beta*(E-E[0]))
p /= p.sum()
k = p@np.diag(R.T@two(K)@R)/V
omega = E[:, None]-E[None, :]
factor = np.zeros_like(omega)
mask = np.abs(omega) > 1.e-8
np.divide(p[None, :]-p[:, None], omega, out=factor, where=mask)
factor[~mask] = (beta*(p[None, :]+p[:, None])/2)[~mask]
assert np.min(factor) > 0
print("L=3, one electron of each spin, horizontal kinetic density", f"{k:.8f}")
for m in (0, 1):
    q = 2*np.pi*m/L
    f = np.exp(-1j*q*np.arange(L))
    curr = R.T@two(sum(a*b for a, b in zip(f, J)))@R
    dens = R.T@two(np.diag(np.repeat(f, L)))@R
    assert np.linalg.norm(1j*omega*dens-(np.exp(-1j*q)-1)*curr) < 1.e-10
    weights = factor*abs(curr)**2/V
    static = weights.sum()
    print("mode", m, "canonical mass", f"{static:.8f}", "difference", f"{k-static:+.8f}")
    if not m:
        assert abs(k-static) > 1.e-3
        continue
    assert abs(k-static) < 1.e-10
    for tau in (.3, 1., 4., 9.):
        s = omega*tau
        # Kinetic and commutator form computed without the canonical weights.
        value = tau*(k-np.sum((p[None, :]-p[:, None])*abs(curr)**2*omega/(tau**-2+omega**2))/V)
        positive = np.sum(weights*tau/(1+s*s))
        assert abs(value-positive) < 1.e-9
        # Independent quadrature in displacement time.
        x, w = np.polynomial.legendre.leggauss(80)
        A = 0.
        for u, w0 in zip((x+1)/2, w/2):
            delta = dens*np.expm1(1j*s*u)
            A += w0*np.sum(factor*abs(delta)**2)/(2*V*abs(1-np.exp(-1j*q))**2*tau)
        assert positive/16 <= A <= 2*positive
        print("tau", f"{tau:.1f}", "B", f"{positive:.8f}", "A", f"{A:.8f}", "A/B", f"{A/positive:.6f}")
