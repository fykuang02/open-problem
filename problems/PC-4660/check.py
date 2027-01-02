"""Python 3.11 with NumPy. Fixed parameters are toy data."""
import math
import numpy as np


def delays(n, beta):
    f = np.zeros(n)
    f[1] = beta
    for j in range(1, n-1):
        f[j+1] = f[j]*(j-beta)/(j+1)
    return f


def response(f, a, b):
    y = b.copy()
    for t in range(1, len(y)):
        y[t] += a[t]*np.dot(f[1:t+1], y[t-1::-1])
    return y


def integral(t, v, beta):
    # x = exp(h) on a logarithmic grid.
    h = np.linspace(-100., 100., 40001)
    x = np.exp(h)
    q = v*np.exp(beta*h)
    den = np.abs(1-v + q*np.exp(1j*math.pi*beta))**2
    return (math.sin(math.pi*beta)/math.pi * (h[1]-h[0]) *
            np.sum(q*x*np.exp(-(t+1)*np.log1p(x))/den))


def compare(beta, u):
    n, T, a, B = 106, 27, .34, 2.
    f = delays(n, beta)
    t = np.arange(n)
    pulse = np.zeros(n)
    pulse[0] = B
    aa = np.where(t < T, u, a)
    ar = np.full(n, a)
    early = response(f, np.full(n, u), pulse)
    release = pulse.copy()
    release[1:T] = (1-a/u)*early[1:T]
    ma = response(f, aa, pulse)
    mr = response(f, ar, release)
    assert np.max(abs(ma-mr)) < 1e-12
    for j in [1, 19, 24]:
        assert abs(integral(j, u, beta)*B - ma[j]) < 2e-11
    for gain, source in [(aa, pulse), (ar, release)]:
        # Full innovation covariance from an independent triangular solve.
        L = np.maximum(t[:, None]-t, 0)
        K = gain[:, None]*f[L]
        R = np.linalg.solve(np.eye(n)-K, np.eye(n))
        mean = R @ source
        cov = (R*mean) @ R.T
        c = cov[:, 0]
        rec = c[1:]/np.convolve(f, c)[1:n]
        recovered = mean[1:] - rec*np.convolve(f, mean)[1:n]
        assert np.max(abs(rec-gain[1:])) < 1e-11
        assert np.max(abs(recovered-source[1:])) < 1e-11
        print('beta, pre-switch gain, mean(T), Cov(T-1,0)',
              np.round([beta, gain[1], mean[T], c[T-1]], 7))
    # Compare the loading covariance to independent synthetic histories
    # with Poisson-distributed loading pulse.
    rng = np.random.default_rng(45)
    for gain, source in [(aa, pulse), (ar, release)]:
        ns = 40000
        events = np.empty((9, ns))
        events[0] = rng.poisson(B, ns)
        for j in range(1, 9):
            intensity = source[j]+gain[j]*np.sum(
                events[:j]*f[j:0:-1, None], axis=0)
            events[j] = rng.poisson(intensity)
        m = events[8].mean()
        co = np.mean((events[8]-m)*(events[0]-events[0].mean()))
        target = response(f, gain, pulse)[8]
        assert abs(m-ma[8]) < .025 and abs(co-target) < .035
        print('simulation and predicted covariance at bin 8', round(co, 6), round(target, 6))


compare(.38, 1.)
compare(.25, .71)

# Inspect convergence toward the amplitude for a decreasing gain.
n = 8193
f = delays(n, .25)
tt = np.arange(n)
gain = np.where(tt < 20, .71, .34*(20/np.maximum(tt, 1))**.55)
pulse = np.zeros(n)
pulse[0] = 1
m = response(f, gain, pulse)
q = np.array([256, 1024, 4096, 8192])
ratios = m[q]/(gain[q]*f[q]*m.sum())
print('falling gain tail ratios (finite total used)', np.round(ratios, 5))
assert abs(ratios[-1]-1) < .05
