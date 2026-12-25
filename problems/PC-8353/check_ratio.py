"""Finite diagnostics for the three-readout identities.

Run with Python 3 and NumPy using python check_ratio.py.
All matrices are constructed in the spin-z basis. No random sampling is used.
Open-chain checks use the exact finite-volume density projection in K. The
translation-invariant convolution in (5) applies after the volume limit.
"""

import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def compare(val, ref, tol=3e-11):
    err = np.max(np.abs(np.asarray(val) - ref))
    if not err <= tol * (1 + np.max(np.abs(ref))):
        raise ArithmeticError((err, val, ref))
    return float(err)


def fraction(j, k):
    if abs(j - k) != 1:
        return 0.0
    l = min(j, k)
    return 3 * (l + 1) / ((2 * l + 1) * (2 * l + 3))


def test_couplings():
    # Couple j,k directly in the total-magnetic-number-zero subspace.
    # The eigenvector of J^2 with eigenvalue two has total spin one.
    err = 0.0
    for j in range(26):
        for k in (j - 1, j, j + 1):
            if k < 0 or j + k < 1:
                continue
            l = min(j, k)
            m = np.arange(-l, l + 1, dtype=float)
            jj, kk = j * (j + 1), k * (k + 1)
            diag = jj + kk - 2 * m * m
            step = m[:-1] * (m[:-1] + 1)
            off = np.sqrt((jj - step) * (kk - step))
            mat = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
            val, vec = np.linalg.eigh(mat)
            col = np.argmin(np.abs(val - 2))
            compare(val[col], 2)
            err = max(err, compare(abs(vec[l, col])**2, fraction(j, k)))
    print(f"Coupled-spin test through j=25    maximum fraction error {err:.3e}")
    threshold = (2**(2 / 3) - 1.5) / 2 - fraction(6, 7) * 2**(2 / 3) / 4
    print(f"Conditional lower bound (12) at h*=1.5 and N=6    {threshold:.10f}")


def spin_z(length):
    # Rows represent sites, with the left half in the high bits.
    index = np.arange(2**length)
    return np.array([((index >> j) & 1) - 0.5 for j in reversed(range(length))])


def heisenberg(length):
    z = spin_z(length)
    h = np.diag(np.sum(z[:-1] * z[1:], axis=0))
    for j in range(length - 1):
        idx = np.flatnonzero(z[j] != z[j + 1])
        h[idx, idx ^ (3 << (length - 2 - j))] = 0.5
    en, vec = np.linalg.eigh(h)

    def evolution(t):
        return (vec * np.exp(-1j * en * t)) @ vec.T

    return z, evolution


def half_casimir_basis(n):
    # On a row-major vectorized half-chain matrix, ad(S) acts as
    # S (x) I - I (x) S^T. Use the Casimir to resolve both local ranks.
    z = spin_z(n)
    d = 2**n
    plus = np.zeros((d, d))
    for i in range(n):
        low = np.flatnonzero(z[i] < 0)
        plus[low ^ (1 << (n - 1 - i)), low] = 1.0
    casimir = np.zeros((d*d, d*d), dtype=complex)
    for spin in ((plus + plus.T) / 2, (plus - plus.T) / (2j), np.diag(z.sum(axis=0))):
        ad = np.kron(spin, np.eye(d)) - np.kron(np.eye(d), spin.T)
        casimir += ad @ ad
    compare(casimir.imag, 0)
    val, vec = np.linalg.eigh(casimir.real)
    rank = np.rint((np.sqrt(1 + 4 * np.maximum(val, 0)) - 1) / 2).astype(int)
    compare(val, rank * (rank + 1))

    def squared_norms(matrix):
        # Group the row and column indices by half, then transform each half.
        reshaped = matrix.reshape(d, d, d, d).transpose(0, 2, 1, 3).reshape(d*d, d*d)
        coeff = vec.T @ reshaped @ vec
        labels = (n + 1) * rank[:, None] + rank[None, :]
        return np.bincount(labels.ravel(), weights=np.abs(coeff.ravel())**2).reshape(n+1, n+1) / (d*d)

    return squared_norms


def probabilities(ut, us, readings):
    # Implement each middle projection BEFORE taking the modulus squared.
    # Matrix products sum over all states in each degenerate eigenspace.
    labels, inv = np.unique(readings, return_inverse=True)
    ind = np.eye(len(labels))[inv]
    prob = np.empty((len(labels),) * 3)
    for j, m in enumerate(labels):
        selection = np.flatnonzero(readings == m)
        amplitude = us[:, selection] @ ut[selection, :]
        prob[:, j, :] = ind.T @ (np.abs(amplitude.T)**2) @ ind / len(readings)
    compare(prob.sum(), 1)
    q1 = labels[None, :, None] - labels[:, None, None]
    q2 = labels[None, None, :] - labels[:, None, None]
    avg = lambda f: np.sum(prob * f)
    compare([avg(q1), avg(q2)], 0)
    return avg(q1**2), avg((q2 - q1)**2), avg(q2**2), avg(q1 * q2)


def test_chain(length):
    n = length // 2
    z, evolution = heisenberg(length)
    A = np.sum(z[:n], axis=0)
    dim = len(A)
    keep = (A[:, None] == A)
    P = lambda x: keep * x
    # The Gram matrix of the site densities is I/4.
    L = lambda x: np.diag((4 / dim) * ((z @ x.diagonal()) @ z))
    inner = lambda x, y: np.vdot(x, y).real / dim
    norm2 = lambda x: inner(x, x)
    D = lambda u: u.conj().T @ (A[:, None] * u) - np.diag(A)
    ranks = half_casimir_basis(n)
    cjk = np.array([[fraction(j, k) for k in range(n+1)] for j in range(n+1)])
    errors = []
    for t, s in [(0.53, 1.37), (1.37, 0.53), (1.6, 1.6), (3.2, 2.4)]:
        ut, us = evolution(t), evolution(s)
        B, C = D(ut.conj().T), D(us)
        vt, vs, w, cov = probabilities(ut, us, A)
        vtotal = norm2(D(us @ ut))
        K = vt + vs - 2 * inner(L(B), L(C))
        cross = inner(P(B) - L(B), P(C) - L(C))
        errors.extend([
            compare(vt, norm2(B)), compare(vs, norm2(C)),
            compare(cov / w, 0.5 + (vt - vs) / (2 * w)),
            compare(w, vt + vs - 2 * inner(P(B), P(C))),
            compare(w, vtotal + 2 * inner(B-P(B), C-P(C))),
            compare(w, K - 2 * cross),
        ])
        lo = (vtotal + (np.sqrt(vt) - np.sqrt(vs))**2) / 2
        hi = (vtotal + (np.sqrt(vt) + np.sqrt(vs))**2) / 2
        if w < lo - 1e-11 or w > hi + 1e-11:
            raise ArithmeticError("Reflection bound failed")
        # The rank check uses independently constructed left and right
        # superoperators, also for odd and even time combinations.
        odd, even = (D(ut) - B) / 2, (D(ut) + B) / 2
        errors.append(compare(norm2(odd), norm2(D(ut @ ut)) / 4))
        for y in (B, odd, even):
            before, after = ranks(y), ranks(P(y))
            errors.append(compare(before.sum(), norm2(y)))
            errors.append(compare(after, cjk * before))
        if t == s:
            errors.extend([compare(cov / w, 0.5),
                           compare(cross, norm2(P(even) - L(even)) - norm2(P(odd)))])
            low = np.minimum.outer(np.arange(n+1), np.arange(n+1))
            for cutoff in range(1, n+1):
                lhs = ranks(P(odd))[low < cutoff].sum()
                rhs = (w-K) / 2 - fraction(cutoff, cutoff + 1) * vtotal / 4
                if lhs < rhs - 1e-11:
                    raise ArithmeticError("Rank bound failed")
        print(f" {length:2d}  {t:4.2f}  {s:4.2f}    {cov/w: .8f}    {w: .8f}    "
              f"{vtotal: .8f}    {K: .8f}    {cross: .8f}")
    return max(errors)


if __name__ == "__main__":
    test_couplings()
    print("Open XXX chain with J=1. Cross is the retained density-orthogonal pairing.")
    print("  L     t     s        Cov/W             W          V(t+s)          K            Cross")
    err = max(test_chain(size) for size in (4, 6, 8))
    print(f"Maximum error in finite-chain identities    {err:.3e}")
    print("All finite tests passed. No asymptotic fit is made.")
