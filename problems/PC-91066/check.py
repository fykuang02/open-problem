"""Finite checks of identities used in passing to the exact half-line."""
import numpy as np
from scipy.linalg import toeplitz, solve

alpha, d = 1/8, 1/216
rng = np.random.default_rng(91066)


def blocks(z):
    # One scalar auxiliary coordinate per sphere for a Schur test only.
    u = z[:, None]-z
    r = abs(u)+np.eye(len(z))
    off = 1-np.eye(len(z))
    a = np.eye(len(z))+alpha*(1/r-d/r**3)*off
    g = np.eye(len(z))+.08/r**3*off
    h = .09*u/r**3
    big = np.block([[a, h.T], [h, g]])
    lift = np.vstack((np.eye(len(z)), -solve(g, h)))
    return a, big, lift, lift.T@big@lift


for n in (8, 21, 80, 150):
    z = np.arange(n, dtype=float)
    a, big, lift, b = blocks(z)
    inv = solve(a, np.eye(n))
    h = inv[:, 0]/inv[0, 0]
    l = np.tril(toeplitz(h))
    t = np.tril(toeplitz(np.r_[0., h[:0:-1]]))
    assert np.max(abs(inv-inv[0, 0]*(l@l.T-t@t.T))) < 1e-12
    assert np.min(-h[1:]) > 0 and h.sum() > 0
    p = rng.normal(size=n)
    p -= np.mean(p)
    x = b@p
    step = 1e-5/np.max(abs(x))
    low, high = (blocks(z+sign*step*x) for sign in (-1, 1))
    derivative = (high[3]-low[3])/(2*step)
    lifted = lift.T@((high[1]-low[1])/(2*step))@lift
    assert np.max(abs(derivative-lifted)) < 1e-8
    mirror = (blocks(z+step*x[::-1])[3]-blocks(z-step*x[::-1])[3])/(2*step)
    assert np.max(abs(mirror+derivative[::-1, ::-1])) < 1e-8
    u = solve(a, np.ones(n))
    print(f'n={n}, RPY prediction sum={1-h.sum():.6f},',
          f'endpoint/mean={u[0]/u.mean():.6f}, Schur test passed')
