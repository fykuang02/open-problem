"""Compare shell and continuum factors with independent normalizations."""
from math import factorial as fac, comb, prod
from fractions import Fraction as Q
import mpmath as mp

def b(ell, Z, E):
    return 2*Z*4**ell*prod(Z*Z + j*j*E for j in range(1, ell+1))/fac(2*ell+1)**2

Z = Q(7, 3)
count = 0
for n in range(1, 19):
    E = -(Z/n)**2
    assert b(n, Z, E) == b(n+1, Z, E) == 0
    for ell in range(n):
        lead2 = ((2*Z/n)**(3+2*ell) * fac(n+ell)
                 / (2*n*fac(n-ell-1)*fac(2*ell+1)**2))
        assert lead2 == 2*Z**2*b(ell, Z, E)/n**3
        # Exponential times a normalized associated Laguerre polynomial.
        p = n-ell-1
        L = [Q((-1)**j*comb(n+ell, p-j), fac(j)*comb(n+ell, p))*(2*Z/n)**j
             for j in range(p+1)]
        prev2, prev1 = Q(0), Q(1)
        for j in range(1, 10):
            c = (-2*Z*prev1 - E*prev2)/(j*(j+2*ell+1))
            direct = sum(v*(-Z/n)**(j-i)/fac(j-i) for i, v in enumerate(L[:j+1]))
            assert c == direct
            prev2, prev1 = prev1, c
        count += 1
print("shell normalizations and radial series through degree nine:", count, "exact")
mp.mp.dps = 55
Z = mp.mpf(7)/3
for k in (mp.mpf("1.8"), mp.mpf(".2"), mp.mpf(".003")):
    error = []
    for ell in range(19):
        p = (mp.exp(mp.pi*Z/k)*abs(mp.gamma(1+ell+1j*Z/k))**2
             / (4*mp.pi*k) * ((2*k)**(ell+1)/fac(2*ell+1))**2)
        error.append(abs(p*(1-mp.exp(-2*mp.pi*Z/k))/b(ell, Z, k*k)-1))
    assert max(error) < mp.mpf("1e-46")
    print("k", k, " gamma normalization relative error < 1e-46")
delta, eta = Q(1, 5), Q(3, 5)
def envelope(ell):
    return ((2*ell+1)*4**ell*delta**(2*ell)*fac(ell)**2/fac(2*ell+1)**2
            * (fac(2*ell+2)/(2*eta)**(2*ell+3) + fac(2*ell)/(2*eta)**(2*ell+1)))
ratio = envelope(301)/envelope(300)
assert abs(ratio - (delta/(2*eta))**2) < Q(1, 1000)
print(f"envelope ratio {float(ratio):.7f}, limit {float((delta/(2*eta))**2):.7f}")
# The angular integral over the polar cosine of (1/|x-h|-1/|x|)^2,
# multiplied by radius squared. Integrate on the ball of radius 2h.
def norm(h):
    def angular(r):
        return (r/h*mp.log((r+h)/abs(r-h)) + 2 - 4*r/max(r, h))
    return mp.sqrt(2*mp.pi*mp.quad(angular, [0, h, 2*h]))
ratio = norm(mp.mpf(".0025"))/norm(mp.mpf(".01"))
assert abs(ratio - mp.mpf(".5")) < mp.mpf("1e-40")
print("cusp L2 ratio under quartering the shift", mp.nstr(ratio, 8))
