"""Exact first-passage obstruction in the periodic PXP sector."""

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
import math
import numpy as np
import sympy as sp
from functools import lru_cache


@lru_cache(None)
def sector(L):
    mask = (1 << L) - 1
    shift = lambda b: ((b << 1) & mask) | (b >> (L - 1))
    refl = lambda b: sum(((b >> j) & 1) << ((-j) % L) for j in range(L))
    oid = {}
    orbit = []
    for b in range(1 << L):
        if b in oid or b & shift(b):
            continue
        x = b
        group = set()
        for j in range(L // 2):
            group.update([x, refl(x)])
            x = shift(shift(x))
        for x in group:
            oid[x] = len(orbit)
        orbit.append(b)
    d = len(orbit)
    # Invariant amplitudes indexed by orbit representatives.
    T = np.zeros((d, d), dtype=np.int64)
    K = np.zeros_like(T)
    C = np.array([(-1) ** b.bit_count() for b in orbit], dtype=np.int64)
    for i, b in enumerate(orbit):
        T[i, oid[shift(b)]] = 1
        for j in range(0, L, 2):
            x = b ^ (1 << j)
            if x in oid:
                K[i, oid[x]] += 1 if (b >> j) & 1 else -1
    assert np.array_equal(T @ T, np.eye(d)) and np.all(C * T == T * C[:, None])
    assert not np.any(K * (C[:, None] + C))
    return T, K, C


def build(L, par):
    T, K, C = sector(L)
    J = T * C
    # Isometric orthogonality uses the orbit weight metric.
    # The columns of K below correspond to (-i)^N real gauge.
    I = np.eye(len(C), dtype=np.int64)
    A = -(K @ K)
    cols = []
    for lam in range(1 + L // 2):
        P = I.copy()
        for k in range(1 + L // 2):
            if k != lam:
                P = P @ (A - k * k * I)
        P = P[:, C == par]
        good = sp.Matrix(P).rref()[1]
        for j in good:
            u = P[:, j]
            u = u // math.gcd(*map(int, u))
            assert np.array_equal(A @ u, lam**2 * u)
            cols.append((lam, u))
    assert len(cols) == sum(C == par)
    PP = I + J
    ids = list(sp.Matrix(PP.T).rref()[1])
    B = PP[ids]
    E = np.stack([B @ u * (lam or 1) for lam, u in cols], axis=1)
    F = np.stack([B @ K @ u for lam, u in cols], axis=1)
    assert not any(np.any(F[:, i]) for i, (lam, _) in enumerate(cols) if lam == 0)
    return E, F, [lam for lam, _ in cols], C[ids]


def poly(lams):
    from math import comb

    return [
        (
            [(-1) ** (j // 2) * comb(l, j) for j in range(0, l + 1, 2)],
            [(-1) ** (j // 2) * comb(l, j) for j in range(1, l + 1, 2)],
        )
        for l in lams
    ]


def horner(c, t):
    y = 0
    for a in reversed(c):
        y = y * t + a
    return y


# Fraction-free elimination, with row exchanges.
def det(rows):
    a = rows
    d = len(a)
    p = 1
    sign = 1
    for i in range(d - 1):
        if not a[i][i]:
            j = next((j for j in range(i + 1, d) if a[j][i]), None)
            if j is None:
                return 0
            a[i], a[j] = a[j], a[i]
            sign = -sign
        q = a[i][i]
        for j in range(i + 1, d):
            f = a[j][i]
            a[j] = a[j][: i + 1] + [
                (v * q - u * f) // p for v, u in zip(a[j][i + 1 :], a[i][i + 1 :])
            ]
        p = q
    return sign * a[-1][-1]


def polys(L, par):
    y = sp.Symbol("y")
    E, F, lams, c = build(L, par)
    d = len(lams)
    coeff = poly(lams)
    E, F = E.astype(object), F.astype(object)

    def mat(t):
        v, w = zip(*[(horner(a, t), horner(b, t)) for a, b in coeff])
        return E * np.array(v, dtype=object) - F * np.array(w, dtype=object)

    g = None
    ds = []
    for trial in range(2):
        indices = np.random.default_rng(23 + trial).permutation(len(E))
        rows = sp.Matrix(mat(2)[indices, :].T).rref()[1]
        if len(rows) != d:
            raise RuntimeError("no full-rank sample")
        ids = indices[list(rows)]
        k = sum(c[ids] != par)
        bound = int((sum(lams) - k) // 2)
        vals = [det(mat(t)[ids].tolist()) for t in range(bound + 1)]
        p = 0
        yprod = 1
        for j in range(bound + 1):
            p += sp.Rational(vals[0], math.factorial(j)) * yprod
            yprod *= y - j
            vals = [b - a for a, b in zip(vals, vals[1:])]
        p = sp.Poly(p, y, domain=sp.ZZ)
        # Direct evaluations, including an extrapolation point.
        for t in (0, 1, 2, 13, bound + 1):
            assert p.eval(t) == det(mat(t)[ids].tolist())
        g = p if g is None else sp.gcd(g, p)

        ds.append(p.degree())
    assert not g.is_zero
    primitive = g.primitive()[1]
    print("  primitive gcd", sp.factor(primitive.as_expr()), flush=True)
    interior = primitive
    while interior.eval(1) == 0:
        interior = interior.exquo(sp.Poly(y - 1, y, domain=sp.ZZ))
    assert interior.count_roots(0, 1) == 0
    return ds, d - sp.Matrix(mat(1)).rank()


def rank_mod(X, p=1009):
    assert sp.isprime(p)
    R = X % p
    i = 0
    for j in range(R.shape[1]):
        idx = np.flatnonzero(R[i:, j])
        if not len(idx):
            continue
        k = idx[0] + i
        R[[i, k]] = R[[k, i]]
        R[i] = R[i] * pow(int(R[i, j]), -1, p) % p
        R[i + 1 :] = (R[i + 1 :] - R[i + 1 :, j : j + 1] * R[i]) % p
        i += 1
    return i


for L in (12, 14, 16):
    T, K, C = sector(L)
    d = len(C)
    idx = int(np.trace(T * C))
    assert idx >= abs(sum(C))
    rank = rank_mod(K + T @ K @ T)
    assert rank == d - idx
    print(
        f"L={L} dimension={d} trC={sum(C)} trTC={idx} modular rank={rank}", flush=True
    )
    endpoint = idx
    for par in (1, -1):
        ds, missing = polys(L, par)
        endpoint += 2 * missing
        print(f"  parity {par:+} minor degrees {ds}, endpoint nullity {missing}", flush=True)
    print("  multiplicity at the automaton", endpoint, flush=True)
print("All rank certificates passed.")
