"""Certified arithmetic for the local RSA envelopes."""
from fractions import Fraction as F
from math import factorial as fac


def atan_bounds(x):
    parts = [(-1)**j*x**(2*j+1)/(2*j+1) for j in range(21)]
    return sum(parts[:-1]), sum(parts)


a, b = atan_bounds(F(1, 5))
c, d = atan_bounds(F(1, 239))
vlo, vhi = 4*(16*a-4*d)/3, 4*(16*b-4*c)/3  # Machin
assert 4 < vlo < vhi < F(419, 100)
t = F(1, 200)


def single(x, m):
    return sum((-x*t)**k/F(fac(k+1)) for k in range(m+1))


def pair(x, f, m):
    # 2 integral, t2 in [0,1], t1 in [0,t2], of the Taylor polynomial
    # of exp(-t*x*(t1+(1-f)*t2)), with f=intersection volume / x.
    return 2*sum((-x*t)**(j+k)*(1-f)**k /
                 F(fac(j)*fac(k)*(j+1)*(j+k+2))
                 for j in range(m+1) for k in range(m+1-j))


def outer(x, up):
    scale = 10**8
    return ((x*scale).__ceil__() if up else (x*scale).__floor__()) / scale


dl = single(vhi, 7)
du = single(vlo, 8)+(vhi*t)**2/6
for r in [F(1), F(5, 4), F(3, 2), F(2)]:
    f = (4+r)*(2-r)**2/16
    lower = pair(vhi, f, 7)/du**2
    upper = (pair(vlo, f, 8)+(vhi*t)**2/3)/dl**2
    assert 0 < lower < upper and upper-lower < F(1, 3000)
    print(f"r={float(r):.2f}   {outer(lower, False):.8f} <= g <= {outer(upper, True):.8f}")

# 3 integral r^2 (1-overlap fraction) dr over [0,1]
spatial = 3*(F(3, 16)-F(1, 96))
assert spatial == F(17, 32)
phi = (1+spatial/(1+F(11, 8)))/8
assert phi == F(93, 608)
print("saturation lower bound", phi)

# The saturation search increases T and takes depth T^2.
for T in (20, 40):
    m = T*T
    err = (10**3*T)*(vhi*T)**m/fac(m+1)
    assert err < F(1, 10**30)
print("ancestor bound below 1e-30 for volume 1000, T=20 and 40")
