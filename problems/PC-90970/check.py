import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from numpy.polynomial.legendre import leggauss

nodes, weights = leggauss(40)
z = (nodes+1)/2
weights = weights/2

def test(gamma):
    W = 10.
    period = gamma**(-2/3)
    a = 8*gamma**(1/3)
    qh, qc = np.sqrt(.75*(1+a)), np.sqrt(1.5*(1-a))
    pieces = [(period/2-W, qh, qh, 4), (W, qh, qc, 4),
              (period/2-W, qc, qc, 1), (W, qc, qh, 1)]
    def advance(H, s, piece):
        L, start, end, temp = piece
        s = np.asarray(s)
        inner = s[..., None]*z
        q = start+(end-start)*inner**2*(3-2*inner)
        rate = 2*gamma*L
        f = np.exp(-rate*(s[..., None]-inner))*temp*q**2
        return H*np.exp(-rate*s)+rate*s*np.sum(f*weights, axis=-1)
    zero_image = 0.
    for piece in pieces:
        zero_image = advance(zero_image, 1., piece)
    H = initial = zero_image/(-np.expm1(-2*gamma*period))
    low, high = 4., 1.
    loss = direct = 0.
    for piece in pieces:
        L, start, end, temp = piece
        q = start+(end-start)*z*z*(3-2*z)
        p = (end-start)*6*z*(1-z)/L
        acc = (end-start)*(6-12*z)/L**2
        theta = advance(H, z, piece)/q**2
        k = (theta/q-acc-gamma*p)/q
        low, high = min(low, k.min()), max(high, k.max())
        loss += L/period*np.dot(weights, p*p+(theta-1.5*np.sqrt(temp))**2/theta)
        direct += L/period*np.dot(weights, .25-temp+theta+p*p)
        H = advance(H, 1., piece)
    assert 1 < low < high < 4 and abs(loss-direct)<1e-13
    assert abs(H-initial)<1e-13 and loss>0
    print("gamma %.0e sampled k [%.7f, %.7f] scaled loss %.6f" %
          (gamma, low, high, loss/gamma**(2/3)))

for gamma in [1e-6, 1e-8, 1e-10, 1e-12]:
    test(gamma)
