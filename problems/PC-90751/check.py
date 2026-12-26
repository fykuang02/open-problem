"""PC-90751. Check finite spin identities and a separate momentum-space sum."""
import os
for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

from itertools import combinations
from math import acos, cos, pi, sin, sqrt
import numpy as np


def comm(a, b):
    return a @ b - b @ a


def wick_r(kernel):
    def minor(sites):
        rows, cols = sites + (1,), sites + (0,)
        return np.linalg.det([[kernel[j - i] for j in cols] for i in rows]).imag
    return minor((-1,)) + minor((2,)) - 2 * minor((-1, 2))


def continuum(v):
    th = acos(v)
    kernel = {j: ((-1j)**j * sin(j * th) / (pi * j) if j else th / pi)
              for j in range(-3, 4)}
    return wick_r(kernel)


def finite(n, v):
    k = np.arange(n) * (2 * pi / n)
    w = -np.sin(k)
    filled = np.flatnonzero(w > v + 1e-12)
    empty = np.flatnonzero(w <= v + 1e-12)
    assert len(filled) >= 2 and len(empty) >= 2
    kernel = {d: np.exp(1j * k[filled] * d).sum() / n for d in range(-3, 4)}
    sea = wick_r(kernel)
    # Momentum-conserving two-hole, two-particle sum. Ordered duplicates
    # are absent since each input and output pair is sorted separately.
    outs = [[] for _ in range(n)]
    for r, s in combinations(empty, 2):
        outs[(r + s) % n].append((r, s))
    phase = np.exp(1j * k)
    scatter = 0.
    for p, q in combinations(filled, 2):
        for r, s in outs[(p + q) % n]:
            element = (phase[p] - phase[q]) * (phase[r] - phase[s])
            scatter += (w[p] + w[q] - w[r] - w[s]) * abs(element)**2
    scatter *= 2 / n**3
    assert abs(sea - scatter) < 1e-11 and sea > 0
    return sea


assert abs(continuum(0.) - (1 / (2 * pi) + 8 / (9 * pi**3))) < 1e-14
for velocity in (-.37, 0., .37):
    rs = [finite(n, velocity) for n in (16, 32, 64, 128)]
    print(f"v={velocity:+.2f} R16,R32,R64,R128 =", *(f"{x:.8f}" for x in rs),
          f"R_infinity={continuum(velocity):.8f}")
print("Wick vs two-particle sum passed at 1e-11 in all 12 rings")


# Build a spin chain in the occupation basis, independently of Fourier signs.
length = 7
sites = list(range(length))
basis = np.arange(1 << length)
occ = np.array([(basis >> j) & 1 for j in sites])
number = np.array([np.diag(row) for row in occ])
eye = np.eye(len(basis))
V = np.diag(((occ[:-1] - .5) * (occ[1:] - .5)).sum(axis=0))
H0 = np.zeros_like(V)
J = []
for bond in range(length - 1):
    hop = np.zeros_like(V)
    starts = basis[(occ[bond] == 1) & (occ[bond + 1] == 0)]
    hop[starts + 2**bond, starts] = 1
    H0 += .5 * (hop + hop.T)
    J.append((hop - hop.T) / (2j))
for x in range(1, length - 2):
    assert np.array_equal(comm(V, comm(V, J[x])),
                          (number[x - 1] - number[x + 2])**2 @ J[x])
    assert np.array_equal(1j * comm(H0, number[x]), J[x - 1] - J[x])

for delta in (-.5, .5):
    gamma = acos(delta)
    H = H0 + delta * V
    p = .41
    helix = np.ones(len(basis), dtype=complex)
    for x in sites:
        helix *= np.where(occ[x], sqrt(p) * np.exp(-1j * gamma * x), sqrt(1 - p))
    left = (H - (length - 1) * delta / 4 * eye) @ helix
    right = -.5j * sin(gamma) * (number[0] - number[-1]) @ helix
    assert np.linalg.norm(left - right) < 1e-13
    assert abs(np.vdot(helix, J[2] @ helix) - sin(gamma) * p * (1 - p)) < 1e-13

    # Direct exponential conjugations and the first-order generator in (7).
    v, W, s, kappa = .37, 2, .61, .23 * delta
    coords = np.arange(length) - 1 - v * s
    interval = np.flatnonzero((coords > 0) & (coords <= W))
    assert min(interval) - 1 > 0 and max(interval) + 2 < length - 1
    X = np.clip(coords, 0, W) @ occ
    dX = -v * sum(number[i] for i in interval)
    B = 1j * comm(V, sum(J[i] for i in interval))
    C = 1j * comm(H, B)
    assert abs(np.vdot(helix, C @ helix)) < 1e-13
    # Negative control. Shifting by one makes B touch the physical endpoint.
    B_edge = 1j * comm(V, sum(J[i + 1] for i in interval))
    edge_value = np.vdot(helix, 1j * comm(H, B_edge) @ helix)
    assert abs(edge_value) > 1e-6
    print(f"Delta={delta:+.1f} endpoint control <C> = {edge_value.real:.8f}")
    eig, U = np.linalg.eigh(B)

    def generator(lam):
        d = np.exp(lam / 2 * X)
        y = np.exp(lam / 2 * kappa * eig)
        Y = (U * y) @ U.conjugate().T
        Yinv = (U / y) @ U.conjugate().T
        return Y @ (lam / 2 * dX - 1j * (d[:, None] * H / d)) @ Yinv

    eps = 1.e-4
    observed = (generator(eps) - generator(-eps)) / (2 * eps)
    target = .5 * (dX + 1j * comm(H, np.diag(X)) + kappa * C)
    assert np.linalg.norm(observed - target, ord="fro") < 1e-8
    print(f"Delta={delta:+.1f} continuity, double commutator, spin helix and "
          "tilt derivative passed (Frobenius error below 1e-8)")
