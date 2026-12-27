"""Compare the rank-one formulas to direct finite-volume diagonalization."""
import numpy as np


def check():
    rng = np.random.default_rng(14875)
    side = 4
    xyz = np.indices((side,)*3).reshape(3, -1).T
    n = len(xyz)
    d = abs(xyz[:, None]-xyz)
    mask = np.minimum(d, side-d).sum(axis=2) <= 1
    b = int(mask[0].sum())
    assert b == 7
    h = np.triu(mask*rng.normal(size=(n, n))/np.sqrt(b))
    h += np.triu(h, 1).T
    nb = np.flatnonzero(mask[0, 1:])
    r = h[1:, 0][nb]
    a = h[1:, 1:]
    lam, v = np.linalg.eigh(a)
    w = v[nb]
    hits = 0
    for k in range(23, 42):
        mid = (lam[k-1]+lam[k])/2
        km = (w/(lam-mid)**2)@w.T
        for theta in (.15, .5, .85):
            x = lam[k-1]*(1-theta)+lam[k]*theta
            hk = h.copy()
            c = (w/(lam-x))@w.T
            g = (w/(lam-x)**2)@w.T
            hk[0, 0] = x+r@c@r
            eigen, u = np.linalg.eigh(hk)
            assert abs(eigen[k]-x) < 2e-10
            assert abs(u[0, k]**2 - 1/(1+r@g@r)) < 2e-10
            assert np.linalg.eigvalsh(g-km/4)[0] > -1e-8
            hits += 1
    print('rank, site weight and midpoint checks:', hits)
    verified = 0
    for eta in (.1, .01, .001):
        for center in (-.5, 0., .5):
            z = center+1j*eta
            rr = r*np.sqrt(eta)*.05
            sigma = rr@((w/(lam-z))@w.T)@rr
            assert abs(sigma) <= eta/2
            hk = h.copy()
            hk[0, 0] = center
            hk[0, nb+1] = hk[nb+1, 0] = rr
            eigen, u = np.linalg.eigh(hk)
            inside = abs(eigen-center) <= 3*eta
            assert np.sum(u[0, inside]**2) >= .3-1e-10
            assert inside.sum() <= 1+np.sum(abs(lam-center) <= 3*eta)
            verified += 1
    print('resonance window and count checks:', verified)


check()
