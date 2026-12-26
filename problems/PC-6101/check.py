"""Stationarity, direct inversion, Schur poles and finite-volume projections."""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'

from math import sqrt, pi
import numpy as np

u, w, tau = 1.15, 1.03, 0.115


def inputs(R):
    qstar = 2*tau/(w + sqrt(w*w-4*u*(1-1/(6*R**2))*tau))
    h = qstar/R
    x = np.r_[0., (u/w)*h*(2*np.arange(1, R+1)-1), 1.]
    return h, h*np.arange(R+1), np.diff(x)


def saddle(q, masses):
    # Original saddle equation before taking differences on the hierarchy
    # Ordinary powers here are entrywise. The product integral is ultrametric.
    differences = np.tril(q[:, None] - q[None, :])
    return -2*tau*q + w*(2*q*(masses @ q) + (differences**2) @ masses) - 2*u*q**3/3


def matrix(q, masses):
    # Complex step differentiation of the initial stationary equations
    eps = 1.0e-24
    jac = np.stack([saddle(q+1j*eps*v, masses).imag/eps
                    for v in np.eye(len(q))], axis=1)
    a = np.sqrt(masses)
    return a[:, None]*jac/a[None, :]


def analytic(R, h, b, m):
    a = 2*w*m[-1]/(u*h)
    z = b/(1+sqrt(1+b))**2
    k = (b-(b+a)*z)/(b+a-b*z)
    y = (z+k*z**(2*R-2))/(1+k*z**(2*R-1))
    return (1/b+(1-y)/2)/(w*h)


worst, residual = 0., 0.
print('R    w h chi(b=-1/3)   w h chi(b=1)   w h chi(b=0.001)')
for R in (1, 2, 3, 6, 12, 24, 48, 96):
    h, q, m = inputs(R)
    residual = max(residual, max(abs(saddle(q, m))))
    A = matrix(q, m)
    v = np.sqrt(m)
    s = u*h*h
    assert np.allclose(A, 2*w*np.minimum.outer(q, q)*np.outer(v,v)-s*np.eye(R+1)/3,
                       rtol=1e-11, atol=2.e-15)
    assert np.linalg.eigvalsh(A)[0] < 0 < np.linalg.eigvalsh(A)[1]
    values = []
    for b in (-1/3, 1., 0.001, -0.05, 30., 1000.):
        direct = v @ np.linalg.solve(A+s*(b+1/3)*np.eye(R+1),v)
        predicted = analytic(R,h,b,m)
        worst = max(worst, abs(1-direct/predicted))
        values.append(w*h*direct)
    print(R, *(f'{value:.7f}' for value in values[:3]))
assert worst < 5e-7 and residual < 2e-15
print('saddle and susceptibility residuals below 2e-15 and 5e-7 (relative)')

# Schur cancellation. The perturbation mixes levels zero and one.
for R in (4, 8, 16, 32, 64):
    h, q, m = inputs(R)
    s = u*h*h
    v = np.sqrt(m)
    C = (matrix(q,m)+s*np.eye(R+1)*4/3)[1:,1:]
    e = np.eye(R)[0]
    r = np.linalg.solve(C, v[1:])
    z = v[0]*e/(e @ r)
    assert np.linalg.norm(z) < 10*s
    base = r @ v[1:]
    for delta in (1., 0.01, 1.e-4):
        A = np.zeros((R+1, R+1))
        A[0,0] = delta*s + z @ np.linalg.solve(C,z)
        A[0,1:], A[1:,0], A[1:,1:] = z, z, C
        assert np.linalg.eigvalsh(A)[0] > 0
        assert abs((v @ np.linalg.solve(A,v))/base - 1) < 1e-9
print('mixed pole with zero uniform-source residue checked for 15 matrices')

print('L    d=7 first Dirichlet weight    p_min L')
for L in (16, 64, 256, 1024):
    j = np.arange(1,L+1)
    weight = (2*np.sin(pi*j/(L+1)).sum()**2/(L*(L+1)))**7
    pmin = 2*sqrt(7)*np.sin(pi/(2*(L+1)))
    print(L, f'{weight:.7f}', f'{pmin*L:.7f}')
assert abs(weight-(8/pi**2)**7)<0.002 and abs(L*pmin-pi*sqrt(7))<0.01
