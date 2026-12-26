"""Torque identities on a small exact graph and a clean continuum check."""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np
from math import pi
from scipy.integrate import quad
from scipy.special import j0

I = np.eye(2)
p = [np.array([[0., 1.], [1., 0.]]), np.array([[0., -1j], [1j, 0.]]),
     np.diag([1., -1.])]
K = np.kron
c = []
for r in range(4):
    A = np.zeros((16, 16))
    for j in range(16):
        if j & (1 << r):
            A[j ^ (1 << r), j] = (-1)**((j & ((1 << r)-1)).bit_count())
    c.append(K(A, np.eye(4)))
S = [[K(np.eye(16), K(a, I) if x == 0 else K(I, a))/2 for a in p]
     for x in (0, 1)]
s = [[sum(a[i, j]*c[2*x+i].T@c[2*x+j]/2
          for i in (0, 1) for j in (0, 1)) for a in p] for x in (0, 1)]
J = .15
H = sum(-c[i].T@c[2+i]-c[2+i].T@c[i] for i in (0, 1)).astype(complex)
for x, v in enumerate((.25, -.41)):
    H += v*sum(c[2*x+i].T@c[2*x+i] for i in (0, 1))
    H += J*sum(A@B for A, B in zip(S[x], s[x]))
E, U = np.linalg.eigh(H)
d = E[None, :]-E[:, None]
T = [S[0][i-2]@s[0][i-1]-S[0][i-1]@s[0][i-2] for i in range(3)]
spec = lambda ops: sum(abs(U.T.conj()@A@U)**2 for A in ops)
spin, torque = spec(S[0]), spec(T)
assert np.max(abs(d*d*spin-J*J*torque)) < 1.e-11
for beta in (20., 200., 2000.):
    weights = np.exp(-beta*(E-min(E)))
    weights /= weights.sum()
    u = d*beta/2
    kernel = np.divide(np.tanh(u), u, out=np.ones_like(u), where=abs(u)>1.e-10)
    m = weights@(spin*kernel).sum(axis=1)
    s0 = .2
    L = weights@(torque/(d*d+s0*s0)).sum(axis=1)
    assert abs(m-.75+weights@(spin*(1-kernel)).sum(axis=1)) < 1.e-12
    assert .75-m >= J*J*L-1.5/np.sqrt(beta*s0)
    print("two-site beta %4d moment %.8f filtered loss %.8f" % (beta, m, J*J*L))

# Clean nearest-neighbour cube: Fourier inversion for D(0).
# Error estimate here is empirical, using successive finite cutoffs.
def dos(R):
    return quad(lambda t: j0(2*t)**3, 0., R, epsabs=1.e-11, limit=5000)[0]/pi


d0 = dos(2400.)
assert abs(d0-dos(1200.)) < 5.e-6
print("cube one-spin D(0) ~ %.6f coefficient D(0)^2/8 ~ %.7f" % (d0, d0*d0/8))

# Recover the logarithm by an independent quadrature of the two-dimensional
# convolution with the fixed central density, restricted to a unit square.
for a in (.01, .001, .0001):
    x = lambda s: quad(lambda u: np.arctan((1+u)/s)/s-np.arctan(u/s)/s,
                       0., 1., epsabs=1.e-10)[0]
    slope = .75*d0*d0*(x(a/10)-x(a))/np.log(10)
    print("width %.4f loss/log slope %.8f" % (a, slope))
assert abs(slope-.75*d0*d0) < 1.e-7
