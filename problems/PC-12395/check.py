"""Reflection-even k=0 ring controls for the folded-energy test."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq

HALF_WIDTH = .025
M = 12


def ring(L):
    mask = (1 << L) - 1
    orbit = np.full(1 << L, -1, int)
    reps, sizes = [], []
    for s in range(1 << L):
        if orbit[s] >= 0:
            continue
        images = set()
        for x in (s, int(f"{s:0{L}b}"[::-1], 2)):
            for _ in range(L):
                images.add(x)
                x = ((x << 1) & mask) | (x >> (L-1))
        orbit[list(images)] = len(reps)
        sizes.append(len(images))
        reps.append(s)
    assert orbit.min() == 0 and sum(sizes) == 2**L
    n = len(reps)
    X = np.zeros((n, n))
    ZZ = np.zeros(n)
    down = np.array([s.bit_count() for s in reps])
    Z = L - 2 * down
    for b, s in enumerate(reps):
        ZZ[b] = L - 2 * (s ^ (((s << 1) & mask) | (s >> (L-1)))).bit_count()
        for j in range(L):
            a = orbit[s ^ (1 << j)]
            X[a, b] += (sizes[b] / sizes[a])**.5
    assert np.max(abs(X - X.T)) < 1e-12
    H = np.diag(-ZZ - .5 * Z) - 1.05 * X
    E, V = eigh(H, driver="evd")
    print(f"L={L} dim={n} edges/L={E[0]/L:.6f},{E[-1]/L:.6f}")
    return np.sqrt(sizes), down, X/L, Z/L, E, V


def test(L, blocks, eps):
    norm, down, X, Z, E, V = blocks
    target = (E[0] + eps*(E[-1] - E[0])) / L
    theta = brentq(lambda t: -np.cos(t)**2 - .5*np.cos(t) - 1.05*np.sin(t) - target,
                   -np.pi/2, 0.)
    psi = norm * np.cos(theta/2)**(L - down) * np.sin(theta/2)**down
    a = V.T @ psi
    w = a**2
    assert abs(w.sum() - 1) < 1e-10 and abs(w @ E/L - target) < 1e-10
    # A finite grid only, chosen identically for all controls.
    ts = np.linspace(np.pi/2, 2*np.pi, 481)
    T = ts[np.argmax(abs(np.exp(-1j*np.outer(ts, E)) @ w))]
    # Mean single-site projector onto the spin orthogonal to the initial one.
    def parent_bar(v):
        return .5 * (v - np.sin(theta) * (X @ v) - np.cos(theta) * Z * v)
    assert np.linalg.norm(parent_bar(psi)) < 1e-12
    harmonic = np.arange(1, M)
    phase = np.exp(-1j * T * np.outer(harmonic, E))
    exact = abs(phase @ w)
    bound = []
    for ph in phase:
        state = V @ (a*ph)
        u = parent_bar(state)
        p = np.vdot(state, u).real
        second = np.vdot(u, u).real
        assert second > p*p
        bound.append(np.sqrt(1 - p*p/second))
    assert np.min(np.array(bound) - exact) > -1e-10
    # Circular sliding window, starting at each occupied phase.
    angle = np.remainder(T*E, 2*np.pi)
    order = np.argsort(angle)
    th = angle[order]
    ends = np.searchsorted(np.r_[th, th+2*np.pi], th + 2*HALF_WIDTH, side='right')
    cdf = np.r_[0., np.cumsum(np.tile(w[order], 2))]
    mass = np.max(cdf[ends] - cdf[:len(w)])

    def fejer(b):
        s = np.sinc(M*HALF_WIDTH/(2*np.pi))**2
        return (1 + 2*((1 - harmonic/M) @ b)) / (M*s)

    assert mass <= fejer(exact) + 1e-10 <= fejer(bound) + 2e-10
    print(f"  eps={eps:.1f} theta={theta:.5f} T={T:.5f} |A1|={exact[0]:.5f} "
          f"mass={mass:.5f} Fourier_cap={fejer(exact):.5f} parent_cap={fejer(bound):.5f}")


if __name__ == "__main__":
    for size in (10, 12, 14, 16):
        blocks = ring(size)
        for energy in (.4, .8):
            test(size, blocks, energy)
