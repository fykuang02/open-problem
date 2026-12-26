"""Static bound tests on specified correlation data, not a many-body simulation."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.integrate import quad_vec

# A trial function is z exp[-r^2/(2 b^2)].  Its gradient has tangential
# eigenvalue t and radial eigenvalue u. Averages below are over directions.
scales = np.array([.3, .6, 1.2, 2.4, 4.8, 9.6])
D = len(scales)


def entries(r):
    s = (r/scales)**2
    t = np.exp(-s/2)
    u = (1-s)*t
    drift = (2*t+u)/3
    gram = (2*np.outer(t, t)+np.outer(u, u))/3
    return np.concatenate((drift, gram.ravel()))


def average(radial):
    v, err = quad_vec(lambda r: radial(r)*entries(r), 0., np.inf,
                      epsabs=1.e-10, epsrel=2.e-13)
    return v[:D], v[D:].reshape((D, D))


d, A = average(lambda r: 2*np.exp(-2*r))
bulk_d, C = average(lambda r: 4*np.pi*r*r)
assert max(abs(bulk_d)) < 2.e-9
assert np.allclose(d, np.array([quad_vec(lambda r: 2*np.exp(-2*r-r*r/(2*b*b))
                                         *(1-r*r/(3*b*b)), 0, np.inf)[0]
                                 for b in scales]))
assert min(np.linalg.eigvalsh(A-np.outer(d, d))) > -1.e-12
# Check the uniform integral independently by the elementary Gaussian formula.
for i, b in enumerate(scales):
    assert abs(C[i, i]-1.25*np.pi**1.5*b**3) < 1.e-8


def test(n, density, halo, mu):
    # Exactly n core draws, a Poisson number of extra draws with the
    # same spatial law, and homogeneous Poisson background.
    drift = (n+halo)*d
    gram = (n+halo)*A+density*C
    var = gram-n*np.outer(d, d)
    assert min(np.linalg.eigvalsh(var)) > 0
    metric = gram+mu*var
    best = 0.
    for j in range(1, D+1):
        val = drift[:j] @ np.linalg.solve(metric[:j, :j], drift[:j])
        assert val >= best-1.e-11
        best = val
    # Direct minimization of the boosted inverse mass in units of 1/M.
    alpha = np.linalg.solve(var+np.outer(drift, drift)+gram/mu, drift)
    inverse = 1-alpha@drift
    assert abs(inverse-1/(1+mu*best)) < 5.e-12
    return best, max(drift**2/np.diag(metric))


print("M=m, n, background density, mean halo, best single, optimized count")
for n in (1, 2, 3):
    for rho, h in ((1.e-4, 0.), (1.e-7, 0.), (1.e-7, 1.)):
        best, single = test(n, rho, h, 1.)
        print(n, "%.1e" % rho, "%.1f" % h, "%.7f" % single, "%.7f" % best)
        assert (best > n) == (h > 0.)
print("mass-ratio dependence on the same static inputs, n=2, density=1e-7, halo=1")
for mu in (.25, .5, 1., 2., 4.):
    print("m/M", "%.2f" % mu, "optimized count %.7f" % test(2, 1.e-7, 1., mu)[0])
