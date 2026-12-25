"""Saturation and higher-dimensional checks of the parity-toggle bound."""
import math
import numpy as np


def cap(a, c):
    z = math.sqrt(max(0., a*a-4*c*c))
    return math.sqrt(max(0., 1-max(0., z-(1-a))**2))


def lower(d, leak):
    a = 1-leak
    return .5*math.sqrt(max(0., a*a-(leak+math.sqrt(max(0., 1-d*d)))**2))


def tight(a, x):
    # Order is even code, odd code, odd leakage, even leakage.
    b = 1-a
    v = a*math.sqrt(max(0., 1-x*x))
    y = 0. if b == 0 or v >= b else -math.sqrt(max(0., 1-(v/b)**2))
    weights = np.array([[a*(1+x), a*(1-x)], [b*(1+y), b*(1-y)]])/2
    g = a*x-b*y
    h = 2*np.sqrt(weights[0]*weights[1]).sum()
    length = math.hypot(g, h)
    q, r = (g/length, h/length) if length else (1., 0.)
    X = np.array([[0., 1.], [1., 0.]])
    W = np.block([[q*X, r*np.eye(2)], [r*np.eye(2), -q*X]])
    P = np.diag([1., -1., -1., 1.])
    rho = np.zeros((4, 4))
    for col, sign in enumerate((1, -1)):
        v = np.kron(np.sqrt(weights[:, col]), [1., sign])/math.sqrt(2)
        rho += np.outer(v, v)
    assert np.linalg.norm(W@W-np.eye(4)) < 1e-13
    assert np.linalg.norm(P@W@P+W) < 1e-13
    assert abs(np.trace(P@rho)) < 1e-13
    assert abs(rho[0, 1]-a*x/2) < 1e-13
    M = (np.eye(4)+W)/2
    d = np.trace(M@(rho-P@rho@P))
    assert abs(d-cap(a, a*x/2)) < 1e-12


n = 0
for i in range(25):
    for j in range(25):
        tight(i/24, j/24)
        n += 1
print("Balanced attaining examples:", n)
rng = np.random.default_rng(14154)
n = 0
for k in (2, 4, 7):
    for rep in range(250):
        rank = 1+rep % (2*k)
        L = rng.normal(size=(2*k, rank))+1j*rng.normal(size=(2*k, rank))
        L[[0, k], :] *= (1, 2, 10, 30, 100)[rep % 5]
        rho = L@L.conj().T
        rho /= np.trace(rho)
        a = (rho[0, 0]+rho[k, k]).real
        c = abs(rho[0, k])
        best = 2*np.linalg.svd(rho[:k, k:], compute_uv=False).sum()
        assert best <= cap(a, c)+1e-12
        assert lower(min(1., best), 1-a) <= c+1e-11
        n += 1
print("Complex mixed-state and pure-state checks:", n)
for leak, d in ((.01, .98), (.03, .95), (.1, .6)):
    c = lower(d, leak)
    print("Leakage <= %.2f, corrected contrast >= %.2f, fidelity floor %.7f"
          % (leak, d, (1-leak)/2+c))
