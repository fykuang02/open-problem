"""Finite-sample upper certificates and the two interaction-picture bridges."""
import os
for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.linalg import expm, eigh

rng = np.random.default_rng(8864)


def chain(fields, full=False, split=False):
    length = len(fields)
    basis = np.array([x for x in range(1 << length)
                      if full or x.bit_count()*2 == length])
    z = 1-2*((basis[:, None] >> np.arange(length)) & 1)
    H = np.diag(z @ fields)
    for i in range(length-1):
        if split and i == length//2-1:
            continue
        np.fill_diagonal(H, H.diagonal()+z[:, i]*z[:, i+1])
        cols = np.flatnonzero(z[:, i] != z[:, i+1])
        rows = np.searchsorted(basis, basis[cols] ^ (3 << i))
        H[rows, cols] += 2
    return basis, z, H


def bridge(fields, t):
    H = chain(fields, full=True)[2]
    H0 = chain(fields, full=True, split=True)[2]
    return expm(1j*t*H0) @ expm(-1j*t*H)


def bridge_test():
    h = rng.uniform(-0.5, 0.5, 8)
    h[[0, 7]] *= 18
    t = 0.02
    V = bridge(h, t)
    small = np.kron(np.eye(2), np.kron(bridge(h[1:7], t), np.eye(2)))
    diff = np.linalg.norm(V-small, 2)
    limit = 18*t*t*np.exp(18*np.e*t-3+1)
    assert 0 < diff <= limit < 1
    basis, _, H = chain(h)
    _, eig = eigh(H)
    state = np.zeros(2**8)
    state[basis] = eig[:, 35]
    sv = lambda a: np.linalg.svd(a.reshape(16, 16), compute_uv=False)
    assert max(abs(sv(V @ state)-sv(state))) < 1e-11
    # Discard fully polarized states of the seed as a norm check.
    G = bridge(h[1:7], t)
    G[:, [0, -1]] = 0
    rem = small - np.kron(np.eye(2), np.kron(G, np.eye(2)))
    errors = np.linalg.norm(rem[:, basis] @ eig, axis=0)**2
    assert abs(errors.sum()-0.) < 1e-10  # only two spectators
    print(f"bridge norm distance {diff:.5e}   bound {limit:.5e}")


def diagnostics(h, P):
    L = len(h)
    ext = np.abs(2*np.arange(L)-L+1) > P
    assert sum(ext) == L-P
    basis, z, H = chain(h)
    E, v = eigh(H)
    pick = np.sort(np.argsort(abs(E-(E[0]+E[-1])/2))[:50])
    assert pick.min() > 0 and pick.max() < len(E)-1
    left, right = E[pick]-E[pick-1], E[pick+1]-E[pick]
    ratio = np.minimum(left, right)/np.maximum(left, right)
    eps = 0.05*np.mean(np.diff(E[pick]))
    bad = np.minimum(left, right) < eps
    u = 0.2
    assert np.all(~bad | (ratio < u) | (np.maximum(left, right) < eps/u))
    T = 32/eps
    filt = np.sinc((E[:, None]-E[pick])*T/(2*np.pi))**2
    phi = v[:, pick]
    pol = phi.T**2 @ z[:, ext]
    m2 = (pol**2).mean(axis=1)
    Q = np.zeros(len(pick))
    for col in z[:, ext].T:
        Q += (filt*(v.T @ (col[:, None]*phi))**2).sum(axis=0)/(L-P)
    assert np.all((Q-m2) <= bad + 4/(T*eps)**2 + 1e-10)
    states = np.zeros((len(pick), 2**L))
    states[:, basis] = phi.T
    side = 2**(L//2)
    w = np.linalg.svd(states.reshape(-1, side, side), compute_uv=False)**2
    S = -(w*np.log(np.maximum(w, 1e-300))).sum(axis=1)/(L/2*np.log(2))
    scale = (1-P/L)/(2*np.log(2))
    assert np.all(S <= 1-scale*m2+1e-11)
    q = Q.mean()-bad.mean()-4/(T*eps)**2
    ceiling = 1-scale*max(0, q)
    assert S.mean() <= ceiling+1e-11
    lower = max(0, q-np.mean(pol.mean(axis=0)**2))
    assert lower <= pol.var(axis=0).mean()+1e-11
    return ratio.mean(), bad.mean(), Q.mean(), m2.mean(), S.mean(), ceiling, lower


bridge_test()
print("8 paired samples per size, nearest 50 to the spectral midpoint")
print(" L  P      r        bad      Q         m2       S_norm   ceiling  var_floor")
for L in (8, 10, 12):
    raw = rng.uniform(-1, 1, (8, L))
    for P in (2, 4, 6):
        h = raw*np.where(np.abs(2*np.arange(L)-L+1) > P, 9., 0.5)
        stats = np.mean([diagnostics(row, P) for row in h], axis=0)
        print(f"{L:2} {P:2}   " + "  ".join(f"{x:.5f}" for x in stats))
print("Gap, memory, entropy and bridge tests passed.")
