"""Strong-window Jacobi pivots on a fixed-density sparse block ensemble."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
from math import log1p
import numpy as np

rng = np.random.default_rng(6550)
m = .20
Q = lambda t: .25*np.log1p(4*m*t)
a = lambda t: 1/(1+4*m*t)
grid = np.linspace(0., 1., 51)
assert abs(Q(1.)-log1p(.8)/4) < 1.e-15


def jacobi(H):
    # Compare to actual 3 by 3 rotations, including the first below threshold.
    H = H.copy()
    off = np.triu_indices(3, 1)
    out = []
    while True:
        k = np.argmax(np.abs(H[off]))
        i, j = off[0][k], off[1][k]
        p = abs(H[i, j])
        if p < 1.:
            # At this stage two surviving entries can have total squared
            # magnitude above one. Remove the larger before testing the rest.
            if (H[off]**2).sum() < 1.:
                return out
        else:
            out.append(p)
        _, U = np.linalg.eigh(H[np.ix_([i, j], [i, j])])
        R = np.eye(3)
        R[np.ix_([i, j], [i, j])] = U
        H = R.T@H@R


for _ in range(500):
    H = np.diag(rng.uniform(-.05, .05, 3))
    H[0, 1] = H[1, 0] = rng.uniform(1., 1.1)
    H[1, 2] = H[2, 1] = rng.uniform(1., 1.1)
    assert jacobi(H) == [np.max(H)]
print("500 exact-selection trimer tests passed")


def empirical(blocks, eta):
    selector, coin, u, v = rng.random((4, blocks))
    solo = selector < eta
    keep = coin < 3*np.where(solo, m, Q(1.))
    t = np.where(solo, u, np.expm1(4*u*Q(1.))/(4*m))[keep]
    has_second = (~solo[keep]) & (rng.random(len(t)) < 4*m*a(t)*(1-t))
    r = t[has_second]+v[keep][has_second]*(1-t[has_second])
    cdf = lambda z: np.searchsorted(np.sort(z), grid)/(3*blocks)
    true = (1-eta)*Q(grid)+eta*m*grid
    errors = [max(abs(cdf(np.r_[t, r])-m*grid)),
              max(abs(cdf(t)-true)), max(abs(cdf(t)-Q(grid)))]
    print("eta %.2f empirical errors marginal %.6f corrected %.6f closure %.6f" %
          (eta, *errors))
    assert max(errors[:2]) < .002
    assert abs(errors[2]-eta*(m-Q(1.))) < .002


for eta in (0., .15, .5, 1.):
    empirical(180000, eta)
for N in (300, 3000, 30000, 300000):
    q = 4*(N-2)/(N*(N-1))
    smooth = -np.log1p(N*q*m*grid)/(N*np.log1p(-q))
    err = max(abs(smooth-Q(grid)))
    assert err*N < 1.
    print("N", N, "N times collision-free crossing discrepancy %.7f" % (N*err))
