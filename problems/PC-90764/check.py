"""Independent collision and harmonic autocorrelation checks. No kinetic fit."""
import os
for env in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[env] = "1"

import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import expm

pi = np.pi


def leg(n):
    x, w = roots_legendre(n)
    return (x + 1) / 2, w / 2


def shell(n, m):
    u, w = leg(n)
    q = pi / 4 * (1 - u[:, None] ** 2)
    d = q*u[None, :]
    e = np.arccos(np.tan(q) * np.cos(d))
    delta = 2*np.sin(2*m*q)*(np.cos(2*m*d) - (-1)**m*np.cos(2*m*e))
    jac = 128 * (pi/2*u[:, None])*q/(np.cos(q)*np.sin(e))
    return 9/(8*pi**2)*np.sum(jac * delta**2*w[:, None]*w[None, :])


def force_cov(t, n, m):
    # One-dimensional spatial Fourier inversion of the harmonic covariance.
    c = np.fft.ifft(np.cos(np.sin(pi*np.arange(n)/n)*t[:, None])).real
    a = (2*c - np.roll(c, 2*m, 1) - np.roll(c, -2*m, 1))
    b = np.roll(c, m, 1) - np.roll(c, -m, 1)
    return 24*np.sum(c**3*a - 3*c**2*b**2, axis=1)


def triangle(t, n, m):
    u, w = leg(32)
    out = 0.
    for k in range(0, t, 8):
        x = k + 8*u
        out += np.dot(8*w*(1-x/t), force_cov(x, n, m))
    return out


def direct(n, m):
    # Matrix harmonic propagator and all 4! cross-pairings of the local force.
    eye = np.eye(n)
    g = (np.roll(eye, 1, axis=1) - eye)/2
    z = np.zeros_like(g)
    l = np.block([[z, g], [-g.T, z]])
    h = np.roll(eye, m, axis=1) - np.roll(eye, -m, axis=1)
    j = np.sum([np.roll(eye, k, axis=1) for k in range(1-m, 1+m)], axis=0)
    rng = np.random.default_rng(273)
    u, p = rng.normal(size=(2, n))
    assert abs((g@p)@j@p - u@j@g.T@u) < 1.e-10
    assert abs(4*u@j@g.T@u**3 - 2*u**3@h@u) < 1.e-10
    err = 0.
    for t in (0., .17, 1.9, 7.3):
        c = expm(t*l)[:n, :n]
        x = 4/n*np.sum(6*c**3*(h@c@h.T) + 18*c**2*(h@c)*(c@h.T))
        err = max(err, abs(x - force_cov(np.array([t]), n, m)[0]))
    assert err < 1.e-10
    return err


if __name__ == "__main__":
    print("T=1, m, finite-ring Wick error, shell(192), shell(384)")
    for m in (1, 2):
        target, fine = shell(192, m), shell(384, m)
        print(f"{m} {direct(17, m):.3e} {target:.10f} {fine:.10f}")
        assert abs(target-fine) < 1.e-6
        print("t, harmonic variance/(2t) N=1536 and N=3072, signed deviation")
        for t in (16, 64, 256, 512, 1024):
            a, b = [triangle(t, n, m) for n in (1536, 3072)]
            print(f"{t:4d} {a:.10f} {b:.10f} {b-fine:+.8f}")
            assert abs(a-b) < 1.e-8
            if t == 512:
                previous = b
        print(f"two-time extrapolation {2*b-previous:.8f}")
        assert abs(b-fine) < .06*fine and abs(2*b-previous-fine) < .01*fine
