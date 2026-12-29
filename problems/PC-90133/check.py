"""Cap sign certificate and radial normalization, exact rational arithmetic."""
from fractions import Fraction as F

v = F(397, 100)
term = total = F(1)
for j in range(1, 14):
    term *= (j - 1 - v) * (j + v) / (3*j*j)
    total += term
    if j >= 4:
        assert term > 0
assert total + term/2 < -F(1, 1000)
print("P_(397/100)(1/3) lower and upper (rounded):",
      "%.12f" % total, "%.12f" % (total + term/2))
b = F(913, 1000)
assert 2*b*(2*b+1) > F(516, 100)
assert v/2 - b > F(107, 100)
print("relative angular exponent exceeds", float(v/2-b))
for beta in (F(3, 4), F(4, 5), b):
    nu = 2*beta
    radial = -(F(3, 4)/2) * ((nu/2) / (nu+F(3, 2)))
    ode = -F(3, 4)*nu / ((nu+2)*(nu+3)-nu*(nu+1))
    assert radial == ode == -3*beta/(4*(4*beta+3))
print("beta integral and radial ODE agree on 3 rational inputs")
