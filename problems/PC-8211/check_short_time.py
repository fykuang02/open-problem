"""Independent checks for (4a), the time-gap bound, and (7a)-(7b).

Only the Python standard library is needed. These are consistency checks.
They do not evaluate the full high-dimensional Gaussian integral.
"""
from math import pi, exp, expm1, gamma, sin, sqrt, log, fsum, isclose
def J(n):
    return gamma(0.5)**(n+1)/gamma((n+1)/2)

# The substitution v/u = sin(theta)^2 removes both endpoint singularities.
def check_beta(n, u):
    N = 32768
    step = pi/(2*N)
    quad = 2 * u**(n/2) * step * (
        fsum(sin(i*step)**n * (4 if i%2 else 2) for i in range(1,N))
        + 1 + int(n==0))/3
    exact = u**(n/2)*J(n+1)/J(n)
    assert isclose(quad, exact, rel_tol=3e-13)
    return abs(quad/exact - 1)

errors = [check_beta(n, u) for n in (0,1,2,3,4,7,15) for u in (1e-5, 0.125, 1, 3.5)]
print(len(errors), 'time integrals, maximum relative deviation %.3g' % max(errors))

# At x=0 all terms in the omitted Fourier tail have the same sign.
count = 0
for delta in (1e-4, 1e-3, 0.01, 0.04, 0.08, 0.15):
    lam = 2*pi**2*delta
    for k in (0,1,3,9):
        tail = 2*fsum(exp(-lam*j*j) for j in range(k+1,k+2001))
        majorant = 2*exp(-lam*(k+1)**2)/(-expm1(-lam*(2*k+3)))
        assert 0 < tail <= majorant*(1+1e-12)
        count += 1
print(count, 'Fourier tails bounded')

for R in (1.1, 2, 8, 80):
    for r in (-4.2, -1, -0.03, 0.065, 0.5, 1, 2.7):
        for j in range(-200,201):
            z = exp(j/20)
            clamped = max(1/R,min(z,R))
            assert abs(z**r-clamped**r) <= (1+z**(2*r))*R**(-abs(r))*(1+1e-12)
            assert abs(r)*clamped**(r-1) <= abs(r)*R**abs(r-1)*(1+1e-12)
print('Clamping and Lipschitz tests passed')

# The reciprocal of p_u(1/2) blows up exponentially. Work in logarithms.
for u in (0.02, 0.01, 0.005, 0.0025, 0.001):
    scale = 1/(8*u)
    images = 2*fsum(exp(-((j+.5)**2-.25)/(2*u)) for j in range(8))
    lp = scale + log(2*pi*u)/2 - log(images)
    print('u=%.5g  log[1/p_u(1/2)]=%.6f  u*log=%.6f' % (u,lp,lp*u))
