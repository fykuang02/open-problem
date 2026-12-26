"""Direct fixed-momentum matrices, then a larger grid of pair transitions."""
from itertools import combinations
import numpy as np

LABELS = ("I", "D", "B", "Y", "C")


def matrices(L, n, momentum):
    # Odd particle number gives periodic fermions for the periodic spin chain.
    assert n % 2
    states = list(combinations(range(L), n))
    lookup = {tuple(s): i for i, s in enumerate(states)}
    d = len(states)
    H, I, D, B, Y = np.zeros((5, d, d))
    for i, s in enumerate(states):
        for j in range(L):
            a, b, c = j, (j + 1) % L, (j + 2) % L
            if a in s and b in s:
                I[i, i] += 1
            if a in s and c in s:
                D[i, i] += 1
            # Hopping signs across the periodic bond follow from odd n.
            if a in s and b not in s:
                t = tuple(sorted(set(s) - {a} | {b}))
                H[lookup[t], i] += 0.5
            if a in s and b in s and c not in s:
                t = tuple(sorted(set(s) - {a} | {c}))
                B[lookup[t], i] += 1
            if a in s and c in s and b not in s:
                t = tuple(sorted(set(s) - {c} | {b}))
                Y[lookup[t], i] += 1
    H = H + H.T
    B = B + B.T + 2 * I
    Y = Y + Y.T
    C = 1j * (H @ I - I @ H)
    momenta = [s for s in states if sum(s) % L == momentum]
    k = 2 * np.pi * np.arange(L) / L
    plane = np.exp(1j * np.outer(np.arange(L), k)) / np.sqrt(L)
    U = np.array([np.linalg.det(plane[np.array(states)[:, :, None], p])
                  for p in momenta]).T
    e = np.cos(k[momenta_array := np.array(momenta)]).sum(axis=1)
    assert np.linalg.norm(H @ U - U * e) < 1e-10
    assert np.linalg.norm(U.conj().T @ U - np.eye(len(e))) < 1e-10
    w = e[:, None] - e[None, :]
    mask = abs(w) > 1e-8
    direct = []
    for V in (I, D, B, Y, C):
        M = U.conj().T @ V @ U
        direct.append(np.sum(abs(M[mask] / w[mask])**2))
        if V is B:
            sn = np.sin(k[momenta_array])
            slopes = 4 / L * (n * (sn**2).sum(axis=1) - sn.sum(axis=1)**2)
            assert np.linalg.norm(M * (~mask) - np.diag(slopes)) < 1e-10
    pair = np.zeros(5)
    for i, s in enumerate(momenta):
        for j, t in enumerate(momenta):
            if not mask[i, j] or len(set(s) - set(t)) != 2:
                continue
            a, b = sorted(set(s) - set(t))
            p, q = sorted(set(t) - set(s))
            K = k[a] + k[b]
            x, y = k[b] - K / 2, k[q] - K / 2
            u, v, z = np.cos(x), np.cos(y), np.cos(K / 2)
            vertex = np.array([1, 4*u*v, 4*z**2,
                               2*(u*np.exp(0.5j*K) + v*np.exp(-0.5j*K)),
                               2j*z*(u-v)])
            pair += abs(vertex * (4/L * np.sin(x) * np.sin(y) / w[i, j]))**2
    assert np.linalg.norm(pair - direct) < 1e-9
    print(f"L={L}, N={n}, momentum index={momentum}, dimension={len(e)}, "
          f"B squared AGP per state={direct[2] / len(e):.7f}, all five matrices PASS")


def large(L):
    # Directed transitions, spectator occupation factor divided out.
    sums = np.zeros(5)
    for parity in range(2):
        m = np.arange(parity, L, 2)
        c = np.cos(np.pi * m[2*m != L] / L)
        x = np.arange(2 - parity, L, 2) * (np.pi/L)
        u = np.cos(x)
        diff = u[:, None] - u[None, :]
        np.fill_diagonal(diff, 1)
        G = (2 / L * np.outer(np.sin(x), np.sin(x)) / diff)**2
        np.fill_diagonal(G, 0)
        uv = np.outer(u, u)
        # |Y|^2 = 4 (u-v)^2 + 16 c^2 u v.
        g0 = G.sum()
        g1 = (G * uv).sum()
        g2 = (G * uv**2).sum()
        gd = (G * diff**2).sum()
        s = (1 / c**2).sum()
        sums += [s*g0, 16*s*g2, 16*(c**2).sum()*g0,
                 4*s*gd + 16*len(c)*g1, 4*len(c)*gd]
    a = 1 if L % 2 else 1/3
    targets = np.array([a*L**3/12, a*L**3/6, 2*L**2/3, (a + 1/3)*L**2, L])
    ratios = sums / targets
    print(f"L={L:4d} ratios to leading terms", " ".join(f"{r:.6f}" for r in ratios))
    if L >= 1000:
        assert np.max(abs(ratios-1)) < 0.025


for args in [(9, 3, 1), (10, 3, 2), (12, 5, 1)]:
    matrices(*args)
print("Order", *LABELS)
for L in (128, 129, 512, 513, 2048, 2049):
    large(L)
print("PASS")
