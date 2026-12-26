"""Normalization checks for the rare-square comparison."""
import os
for name in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[name] = "1"
from math import log, pi, sqrt, ceil
import numpy as np
from scipy.linalg import eigh_tridiagonal

for ell in range(2, 26):
    lap = np.diag([1]+[2]*(ell-2)+[1])-np.eye(ell, k=1)-np.eye(ell, k=-1)
    smallest = np.linalg.eigvalsh(lap)[1]
    assert smallest >= 4/ell**2
    assert abs(smallest-4*np.sin(pi/(2*ell))**2) < 1.e-12
print("open-square Poincare constant checked via path spectrum, sides 2 to 25")
print("unit normal bonds, rigorous log-density lower estimates (rounded for printing)")
print("mu    side   log p lower estimate   charge cost upper bound   T ceiling")
for mu in (1., .25, .0625, .015625):
    ell = ceil(sqrt(4/mu))
    M, width = 100*ell**4, mu/(32*ell)
    a = -.5*((M+1)**2+log(2*pi))
    b = log(2*width)-.5*(width**2+log(2*pi))
    lower = 2*ell*(ell-1)*a+4*ell*b
    Zupper = 1+2/(np.exp(.5)-1)
    Tmax = mu/(4*ell**2*(10*sqrt(M)+log(Zupper)))
    assert ell**(-2)+8*ell*width <= mu/2+1.e-15
    assert 3*mu/4-Tmax*ell**2*(10*sqrt(M)+log(Zupper))-8*ell*width >= .24999*mu
    print(f"{mu:.6f} {ell:4} {lower:.6e} {mu/2:.8f} {Tmax:.5e}")


def test_two_rotors(J, cutoff):
    # In charge q the pair basis is (n, q-n).
    n = np.arange(-cutoff, cutoff+1)
    off = -0.5*J*np.ones(len(n)-1)
    e0, x = eigh_tridiagonal(n.astype(float)**2, off, select="i", select_range=(0, 0))
    e1 = eigh_tridiagonal((n*n+(1-n)**2)/2., off, eigvals_only=True, select="i",
                          select_range=(0, 0))
    v = x[:, 0]
    expanded = np.r_[v, 0]+np.r_[0, v]
    m = np.arange(-cutoff, cutoff+2)
    d = (m*m+(1-m)**2)/2.-e0[0]
    numerator = (expanded*d)@expanded-J*expanded[1:]@expanded[:-1]
    assert abs(numerator-1.) < 2.e-9
    return np.array([e1[0]-e0[0], numerator/(expanded@expanded)])


print("two-rotor J, unit-charge gap, A-trial cost")
for j in (1., 10., 100., 1600.):
    gap, trial = test_two_rotors(j, 96)
    assert np.linalg.norm(test_two_rotors(j, 64)-[gap, trial]) < 1.e-8
    assert 0.25-1.e-9 <= gap <= trial+1.e-9
    print(f"{j:.1f} {gap:.8f} {trial:.8f}")
