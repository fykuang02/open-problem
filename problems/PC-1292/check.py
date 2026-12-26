"""Static radial overlap checks, k_F = 1, using occupied blocks only."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
from math import pi, log, sqrt, sin, asinh, exp, tanh


def block(K, a, extra=0):
    L = pi*K
    k = np.arange(1, K+extra+1)[:, None]/K
    j = np.arange(1, K+1)
    if a > 0:
        j = j[1:]
    delta = lambda q: np.arctan(-a*q)+(pi if a > 0 else 0.)
    q = (pi*j-delta(j/K))/L
    for _ in range(15):
        q = (pi*j-delta(q))/L
    assert np.max(np.abs(L*q+delta(q)-pi*j)) < 2e-10
    v0 = np.sqrt(2/(L-a/(1+(a*q)**2)))*np.sin(delta(q))
    rows = np.sqrt(2/L)*k*v0/(k*k-q*q)
    if a > 0:
        b = brentq(lambda u: u-tanh(L*u)/a, .5/a, 1/a+1.e-10)
        z = exp(-2*b*L)
        # exp(-br) - exp(-2bL+br), normalized at r=0
        b0 = (1-z)/sqrt((1-z*z)/(2*b)-2*L*z)
        rows = np.column_stack((np.sqrt(2/L)*k*b0/(k*k+b*b), rows))
    return rows


def data(K, a, t):
    U = block(K, a)
    d = np.linalg.svd(U, compute_uv=False)
    p = 1-d*d
    assert min(p) > -1.e-10
    return np.array([p.sum(), p@(1-p), np.log1p(np.expm1(t)*p).sum(),
                     2*np.log(d).sum()])


t = 1.1
for a in (-2., 2.):
    delta = np.arctan(-a)+(pi if a > 0 else 0.)
    c = sin(delta)**2
    mgf = asinh(sqrt(c*(exp(t)-1)))**2/pi**2
    symbol = lambda x: np.log1p((exp(t)-1)*c/np.cosh(pi*x)**2)
    assert abs(mgf-quad(symbol, -10, 10, epsabs=1.e-12)[0]/(2*pi)) < 1.e-11
    exact = np.array([c, c-2*c*c/3, mgf*pi*pi, -delta**2])/pi**2
    print("a =", a, "log slopes: mean, variance, cumulant(t=1.1), log P0")
    print("target ", " ".join("%.7f" % x for x in exact))
    prev = data(48, a, t)
    for K in (96, 192, 384, 768):
        out = data(K, a, t)
        slopes = (out-prev)/log(2)
        prev = out
        print("%4d   " % K, " ".join("%.7f" % x for x in slopes))
    assert max(abs((slopes-exact)[[0, 2, 3]])) < .001 and abs(slopes[1]-exact[1]) < .008

K = 80
U = block(K, -2., 5)
X = np.linalg.solve(U[:K].T, U[K:].T).T[:, -5:][:, ::-1]
E = np.arange(K+1, K+6)**2
F = np.arange(K, K-5, -1)**2
for s in (2, 3, 4, 5):
    observed = abs(np.linalg.det(X[:s, :s])/np.prod(np.diag(X)[:s]))
    ratio = np.prod([abs((E[i]-E[j])*(F[i]-F[j])/
                         ((E[i]-F[j])*(E[j]-F[i])))
                     for i in range(s) for j in range(i)])
    print("pairs", s, "minor/product %.10g" % observed)
    assert abs(ratio-observed) < 5.e-12
for s in (16, 64, 256, 1024):
    i, j = np.triu_indices(s, 1)
    normlog = (2*np.log((j-i)/(i+j+1))).sum()/s**2
    print("edge pairs", s, "scaled log-ratio %.7f" % normlog)
assert abs(normlog+2*log(2)) < .01
