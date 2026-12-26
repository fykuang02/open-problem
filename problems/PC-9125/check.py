"""Independent spin matrices and equal-time strengths for PC-9125."""
import numpy as np


def run(L, fixed):
    basis = [s for s in range(1 << L) if fixed is None or s.bit_count() == fixed]
    pos = {s: i for i, s in enumerate(basis)}
    d = len(basis)
    eye = np.eye(d)
    norm = np.linalg.norm

    def close(a, b):
        assert norm(a - b) < 2e-10

    def swap(a, b):
        a, b = a % L, b % L
        m = (1 << a) + (1 << b)
        return eye[:, [pos[s ^ m if (s >> a ^ s >> b) & 1 else s] for s in basis]]

    def h(a, b):
        return swap(a, b) / 2 - eye / 4

    def comm(a, b):
        return a @ b - b @ a

    cells = range(0, L, 3)
    terms = [h(j, j + 1) for j in range(L)]
    H = sum(terms)
    Q = 1j * sum(comm(v, terms[(j + 1) % L]) for j, v in enumerate(terms))
    close(comm(Q, H), 0)
    K = sum(swap(j, j + 1) / 2 for j in cells)
    W = 1j * comm(K, H)
    V = sum(h(j - 1, j) + h(j + 1, j + 2) - h(j - 1, j + 1) - h(j, j + 2)
            for j in cells) / 2
    close(-1j * comm(K, W), V)
    close(comm(H, 1j * comm(K, Q)) + comm(W, Q), 0)
    close(norm(V), norm(W))
    if fixed is None:
        close(norm(V)**2 / (d * L), 1 / 16)

    k = np.pi / 3
    # Descend the one-magnon vector into the chosen sector, if necessary.
    m = 1 if fixed is None else fixed
    u = np.array([sum(np.exp(1j * k * j) for j in range(L) if s >> j & 1)
                  if s.bit_count() == m else 0j for s in basis])
    u /= norm(u)
    close(Q @ u, np.sqrt(3) / 4 * u)
    close(u @ V @ u, -np.exp(1j * k) / 3)
    close(abs(u @ comm(V, Q) @ u), np.sqrt(3) / 6)

    Z = [np.diag([0.5 - ((s >> j) & 1) for s in basis]) for j in range(L)]
    for lam in (-2.0, 0.23):
        theta = np.arctan(lam)
        g = np.hypot(1, lam) - 1
        U = eye
        for j in cells:
            U = (np.cos(theta / 2) * eye + 1j * np.sin(theta / 2) * swap(j, j + 1)) @ U
        close(U @ (H + g * V) @ U.conj().T, H + lam * W)
        for j in cells:
            close(comm(U, sum(Z[j:j + 3])), 0)
        if fixed is None:
            a = np.exp(2j * np.pi / L)
            F = sum(a**j * Z[j] for j in range(L))
            close(norm(comm(F, U)) / norm(F), 2 * abs(np.sin(theta / 2) * (1 - a)) / np.sqrt(6))

    # Compare a finite-time cell correlator by independent eigendecompositions.
    def evolve(Hx):
        e, v = np.linalg.eigh(Hx)
        A = (v * np.exp(-1.173j * e)) @ v.conj().T
        return np.trace(A.conj().T @ sum(Z[:3]) @ A @ sum(Z[3:6])) / d

    close(evolve(H + g * V), evolve(H + lam * W))
    print(f"L={L} down={fixed if fixed else 'any'} dim={d} "
          f"|< -k | [V,Q] | k >|={abs(u @ comm(V, Q) @ u):.10f} PASS")


run(6, None)
run(12, 1)
run(12, 6)
print("Both signs tested. Cell dynamics, spin strengths and charge identities passed.")
