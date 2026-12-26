"""Beth-Uhlenbeck, finite-N spin combinatorics and a retuned kinetic path."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
from math import pi, exp, sqrt, acos, comb
from scipy.integrate import quad
from scipy.special import erfcx
import numpy as np
from scipy.linalg import eigh

a = 1/pi
F = 2/pi*(acos(a)/(1-a*a)**1.5-a/(1-a*a))
val = quad(lambda x: 4*x*x*exp(-x*x)*erfcx(a*x)/sqrt(pi), 0., 13.)[0]
assert abs(val-F) < 1.e-11
for x in (.1, 1., 2., 5.):
    z = a*x
    ph = quad(lambda k: exp(-k*k)*z/(k*k+z*z)/pi, 0., 15., epsabs=1.e-12)[0]
    assert abs(ph-.5*erfcx(z)) < 1.e-10
print("retained mixed-pair fraction %.10f" % F)
print("delta b2 spherical %.10f full %.10f" % (F/sqrt(2), 1/sqrt(2)))
print("fixed density change / (beta n^2 lambda^3) %.10f" % ((1-F)/sqrt(2)))
print("coefficient in Pauli units %.10f" % (16*(1-F)/(9*sqrt(2*pi))))
for N in (2, 4, 10, 20, 80, 200):
    ex = lambda g: sum(comb(N, r)*g(2*r-N) for r in range(N+1))/2**N
    unlike = lambda m: (N*N-m*m)/4
    cov = ex(lambda m: (m*m-N)*unlike(m))
    slope = cov*sqrt(2)*(F-1)/N**2
    assert abs(slope-(1-1/N)*(1-F)/sqrt(2)) < 2.e-13
    print("N", N, "single-pair slope %.9f" % slope)

# Finite quadratic toy of one mixed sector with rank-one attraction and
# a polarized spectator sector. A nonsimultaneously diagonalizable path.
eps = np.array([.4, .8, 1.1, 2.0])
outside = np.array([0., 0., 1., 1.])
A = np.ones((4, 4))
D = np.diag(outside)
beta = .7


def result(s):
    energy = eps+s*outside
    g = -1/sum(1/energy)
    gp = -g*g*sum(outside/energy**2)
    Z, numerator, force, cross = (0.,)*4
    for q, multiplicity in ((0, 1), (2, 2)):
        H = np.diag(energy)+(g*A if q == 0 else 0)
        derivative = D+(gp*A if q == 0 else 0)
        E, U = eigh(H)
        p = multiplicity*np.exp(-beta*E)
        r = p@np.diag(U.T@derivative@U)
        Z += p.sum()
        numerator += q*q*p.sum()
        force += r
        cross += q*q*r
    return beta*numerator/Z, -beta**2*(cross/Z-force*numerator/Z**2)


delta = result(120.)[0]-result(0.)[0]
identity = quad(lambda s: result(s)[1], 0., 120., epsabs=1.e-12)[0]
assert abs(delta-identity) < 2.e-12
print("toy endpoint and covariance path %.9f %.9f" % (delta, identity))
