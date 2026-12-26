"""Radial Bose moments and a gap-sensitive three-mode kinetic test."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import zeta


def moment(j):
    expected = math.factorial(j)*zeta(j, 1)
    def f(x):
        return x**j*math.exp(-x)/math.expm1(-x)**2
    got = quad(f, 0, np.inf, epsabs=1e-10, epsrel=1e-12)[0]
    assert abs(got/expected-1) < 1e-12
    return got


i2,i3,i4,i5,i6 = [moment(j) for j in range(2,7)]
B = i2-i3**2/i4
J = i5-i3*i6/i4
print('B %.9f  J %.9f  J^2/B %.9f'%(B, J, J**2/B))
print('dimensionless prefactor %.9f'%(2*J**2/(B*math.pi**2)))

# Differentiate the dispersion at fixed momentum with nonunit sound speed.
rho, tau, mass = 1.3, 0.4, 1.7
def speed(n):
    return 1.8+n**2
def curvature(n):
    return -(2+n)/(8*mass**2*speed(n)**2)
c = speed(rho)
p = np.array([0.09,0.21,0.6])
x = p*c/tau
def disp(n):
    return speed(n)*p*(1+curvature(n)*p**2)
eps = 1.e-21
lhs = disp(rho+1j*eps).imag/eps-2*rho/c*disp(rho)
slope = curvature(rho+1j*eps).imag/eps
rhs = tau**3*x**3*slope/c**2
assert np.allclose(lhs, rhs, rtol=1e-10, atol=1e-15)
print('fixed-momentum sound speed %.8f, derivative check passed'%c)

# Basis of number mode plus two fast directions, no conserved energy in basis.
U = np.diag([0.,0.008,1.])
S = np.array([[1., .16, .4], [.16, 1., .1], [.4, .1, 1.]])
v = np.array([1.,.5,-.7])
assert np.linalg.eigvalsh(S)[0] > 0
d1, d2 = [np.sqrt(sum(z[1:]**2 / U.diagonal()[1:])) for z in [v,S[0]]]
for eta in [10,100,1e4,1e7]:
    K = eta*U+S
    D = v @ np.linalg.solve(K,v)
    bound = (d1+d2)**2/(eta-d2*d2)
    assert 0 <= D-1 <= bound
    lam, vec = np.linalg.eigh(K)
    maxerr = 0.
    for s in [.01, .3, 1., 10.]:
        x = s*lam
        scaled = s*s * ((vec.T@v)**2 @ ((x+np.expm1(-x))/x**2))
        assert scaled >= s*s/(2+s)-1e-10
        maxerr = max(maxerr, abs(scaled-(s+math.expm1(-s))))
    print('eta %g  D/D* %.9f  excess bound %.9g  crossover error %.9g'%(eta,D,bound,maxerr))
assert maxerr < .001
