"""Ring tests for Fourier profile stability. Run with python -I check.py."""
from itertools import combinations

import numpy as np

L = 8
M = 2
KAPPA = 0.7
ETA = 2
LAMBDA = 0.17
TIME = 1.375
Q = 0.73
DIM = 2**L
EDGES = [(i, j, min(j-i, L-j+i)) for i, j in combinations(range(L), 2)]


def couplings(r):
    f = (np.sinh(KAPPA) / np.sinh(KAPPA * r))**2
    return f, np.cos(ETA * r) * f


def sector(n):
    states = [z for z in range(DIM) if z.bit_count() == n]
    index = {z: i for i, z in enumerate(states)}
    signs = 2 * ((np.array(states)[:, None] >> np.arange(L)) & 1) - 1
    h = np.zeros((len(states), len(states)))
    v = np.zeros_like(h)
    for i, j, r in EDGES:
        # Pair exchange in the physical spin basis.
        spin = np.diag(signs[:, i] * signs[:, j] * 0.25)
        for col, z in enumerate(states):
            if signs[col, i] != signs[col, j]:
                spin[index[z ^ (1 << i) ^ (1 << j)], col] = 0.5
        f, w = couplings(r)
        h += f * spin
        v += w * spin
    return signs, h, v


def packet(signs, n):
    return signs[:, :n] @ np.exp(1j * Q * np.arange(n)) / np.sqrt(n)


def kernel(h):
    levels, vec = np.linalg.eigh(h)
    u = (vec * np.exp(-1j * TIME * levels)) @ vec.T
    return np.abs(u)**2


def integral(h, v, a):
    # Direct quadrature of the time integral of the commutator in Section 2.
    energies, basis = np.linalg.eigh(h)
    gaps = energies[:, None] - energies[None, :]
    v = basis.T @ v @ basis
    a = basis.T @ (a[:, None] * basis)
    nodes, weights = np.polynomial.legendre.leggauss(24)
    value = 0j
    for y, wt in zip(nodes, weights):
        u = TIME * (1 + y) / 2
        left = a * np.exp(1j * (TIME-u) * gaps)
        right = a.conj().T * np.exp(-1j * u * gaps)
        value += 1j * wt * np.sum((v @ left - left @ v) * right.T)
    return TIME * value / 2


def main():
    c = np.zeros(L)
    fourth = 0.
    lengths = [M, 2*M]
    packet_values = np.zeros(2, complex)
    packet_norms = np.zeros((2, 2))
    slope = integral_slope = 0j
    step = 1e-5
    for n in range(L + 1):
        signs, h0, v = sector(n)
        h = h0 + LAMBDA*v
        k = kernel(h)
        c += signs.T @ k @ signs[:, 0] / DIM
        fourth += np.sum((v @ v)**2) / DIM
        for index, size in enumerate(lengths):
            a = packet(signs, size)
            packet_values[index] += a @ k @ a.conj() / DIM
            packet_norms[index] += [np.sum(abs(a)**p) / DIM for p in (2, 4)]
        a = packet(signs, 2*M)
        dk = (kernel(h + step*v) - kernel(h - step*v)) / (2*step)
        slope += a @ dk @ a.conj() / DIM
        integral_slope += integral(h, v, a) / DIM
    assert abs(c.sum() - 1) < 1e-12
    assert np.max(abs(packet_norms[:, 0] - 1)) < 1e-12
    assert np.all(packet_norms[:, 1] <= 3)
    assert np.max(abs(packet_values)) <= 1 + 1e-12
    # On this even ring each fixed-separation graph is a matching or
    # a union of even cycles, hence splits into at most two matchings.
    bound = sum(abs(couplings(r)[1]) * 2 * 3**0.25 * 0.75 * (L/2)**0.5
                for r in range(1, L//2 + 1))
    assert fourth**0.25 <= bound
    offsets = np.arange(1-2*M, 2*M)
    terms = np.exp(1j * Q * offsets) * c[offsets % L]
    for n, value in zip(lengths, packet_values):
        weighted = terms @ np.maximum(1-abs(offsets)/n, 0)
        assert abs(value - weighted) < 1e-12
    flat = terms @ np.minimum(1, 2-abs(offsets)/M)
    assert abs(2*packet_values[1] - packet_values[0] - flat) < 1e-12
    assert abs(integral_slope) > 1e-4
    assert abs(slope - integral_slope) < 1e-8
    print(f"L={L}, all {DIM} spin states, sum C={c.sum():.8f}")
    print("packet fourth moments:", *(f"{v:.8f}" for v in packet_norms[:, 1]))
    print(f"perturbation fourth norm={fourth**0.25:.8f}, bound={bound:.8f}")
    print(f"two-packet combination={flat.real:.8f}")
    print(f"derivative from quadrature={integral_slope.real:.7f}")
    print(f"derivative from finite differences={slope.real:.7f}")
    print("PASS")


if __name__ == "__main__":
    main()
