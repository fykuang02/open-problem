"""Jacobi transversality and a first-order dressed action. Needs NumPy."""
import numpy as np
from itertools import product
from math import comb
from fractions import Fraction as F


def response(E, x0, xm, y, z, m):
    a, b = x0, xm
    for u in [y]+[z]*(m-1):
        a, b = (E-u)*a-b, a
    return a


def cheb(X, n):
    a, b = 1, 0
    for _ in range(n):
        a, b = X*a-b, a
    return a


for m in range(1, 9):
    E = [F(i-3, 5) for i in range(m)]
    x = [F(i+3, 8) for i in range(m)]
    xm = [F(2-i, 3) for i in range(m)]
    k = [(-1)**i for i in range(m)]
    nonzero = False
    for z in range(2*m-1):
        def G(y):
            return sum(K*response(e, a, b, y, z, m)**2 for K, e, a, b in zip(k, E, x, xm))
        lhs = (G(1)-2*G(0)+G(-1))/2
        rhs = sum(K*a*a*cheb(e-z, m-1)**2 for K, e, a in zip(k, E, x))
        assert lhs == rhs
        nonzero |= lhs != 0
    assert nonzero and all(comb(2*m-2, q) for q in range(m))
print('exact block coefficient tests, m=1..8 passed')

n = 7
rng = np.random.default_rng(8432)
v = rng.uniform(-3, 3, n)
H = np.diag(v)+np.diag(np.ones(n-1), 1)+np.diag(np.ones(n-1), -1)
E, U = np.linalg.eigh(H)
coeff = np.array([1, -1, 0, 0, -1, 1, 0])
derivative = (U**2) @ coeff
dh = 1.e-5
fd = []
for x in range(n):
    Fm = np.zeros_like(H)
    Fm[x, x] = dh
    fd.append(coeff @ (np.linalg.eigvalsh(H+Fm)-np.linalg.eigvalsh(H-Fm))/(2*dh))
assert np.max(abs(derivative-np.array(fd))) < 2.e-8
print('eigenvalue-combination gradient max error < 2e-8')

g = 0.31
tensor = g*np.einsum('ij,ik,il,im->jklm', U, U, U, U)
A = np.zeros_like(tensor)
for j, k, l, m in product(range(n), repeat=4):
    if sorted((j, l)) != sorted((k, m)):
        den = E[j]-E[k]+E[l]-E[m]
        assert abs(den) > 1.e-9
        A[j, k, l, m] = tensor[j, k, l, m]/den


def C(a, b, c):
    return np.einsum('jklm,k,l,m->j', A, a, b.conj(), c)


z0 = rng.normal(size=n)+1j*rng.normal(size=n)
z0 /= np.linalg.norm(z0)
for amp in (.2, .1, .05, .025):
    z = amp*z0
    y = U @ z
    zdot = -1j*(E*z+g*U.T @ (abs(y)**2*y))
    w = z+C(z, z, z)
    wdot = zdot+C(zdot, z, z)+C(z, zdot, z)+C(z, z, zdot)
    mass6 = (np.vdot(w, w)-np.vdot(z, z)).real/amp**6
    per_mode = 2*(np.conj(w)*wdot).real
    resid6 = np.max(abs(per_mode))/amp**6
    if amp == .2:
        first = mass6
    assert abs(first-mass6) < 2.e-8 and mass6 > 0
    assert 1.e-7 < resid6 < 5
    print('amplitude', amp, 'mass excess/a^6', round(mass6, 7),
          'max action drift/a^6', round(resid6, 7))
