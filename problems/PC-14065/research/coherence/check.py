"""Power margins, signed-sum identities, and Lanczos dispersion at finite depth."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


def cubic(x):
    return 10*x**3 - 29*x**2 + 33*x - 12


lo, hi = (F('0.6571131117788859'), F('0.6571131117788860'))
assert cubic(lo) < 0 < cubic(hi)
for h in (lo, hi):
    z, delta = 1/h, (6-9*h)/(h-F(1, 2))
    ell = 2*z + 2*h - 3
    a = F('1.15')
    assert a < ell and a*2*h + ell < 3
    assert (2*h-1)*(z-a) > F('0.05')
    assert 1/delta - z + 1 - a*h > F('0.05')
    variation = 1-h-F(1, 3)
    deletion = F(1, 3) - F(1, 100) - (2*h-1)
    assert min(variation, deletion) > F('0.009')
    assert h-1+(1-ell)/2-1 == -z
    # Group sum of squared norms at lag d.
    assert a - ell - (a-1) + 2*h*a-2 == 2*(a-z)-(a-1)+(a-1)*(2*h-1)
    for j in range(101):
        b = (a-1)*j/100
        assert (b-(a-1))/2 + b*(h-1) <= (a-1)*(h-1)
print(f"Consecutive runs. Margins in N: {float(variation):.10f}, {float(deletion):.10f}")
print(f"Gaussian averaging margin in r: {float(3-a*2*h-ell):.10f}")

# Exact identity between the sum of differences and its dual.
v = [F((17*j+3)**2 % 29, 31) for j in range(32)] + [F(0)]
sign = [F(1 if v[i] >= v[i+1] else -1) for i in range(32)] + [F(0)]
assert sum((sign[j]-sign[j-1])*v[j] for j in range(33)) == sum(
    abs(v[j]-v[j+1]) for j in range(32))

# Enclose z_n with directed square roots. m_n and x_n are rational.
path = Path(__file__).resolve().parents[1] / 'further' / 'jacobi_output.txt'
b2 = [F(0)] + [F(line.split()[2])/F(line.split()[4])
                 for line in path.read_text(encoding="utf8").splitlines()
                 if line.startswith("b^2 ")]
assert len(b2) == 13
w, x, mass, zlo, zhi = F(1), F(0), F(0), F(0), F(0)
scale = 10**24
precision = 10**10
terms = []


def show(v, upper=False):
    k = -((-v*precision)//1) if upper else v*precision//1
    return f"{k//precision}.{k%precision:010d}"


print("depth    D_lower       D_upper       left ratio     right ratio (last two rounded down)")
for i in range(6):
    h2 = 1/b2[2*i+1]
    k = isqrt((h2.numerator * scale**2)//h2.denominator)
    a, b = F(k, scale), F(k+1, scale)
    assert a*a <= h2 < b*b
    zlo, zhi = zlo+a, zhi+b
    terms.append((w, h2/w))
    x += h2/w
    mass += w
    w *= b2[2*i+1]/b2[2*i+2]
    assert x*mass == sum(m*l for m,l in terms) + sum(
        m1*l2+m2*l1 for j,(m1,l1) in enumerate(terms) for m2,l2 in terms[:j])
    lower, upper = x*mass/zhi**2, x*mass/zlo**2
    assert upper >= 1 and upper-lower < F(1, 10**21)
    print(i+1, "     ", show(lower), show(upper, True),
          show(mass/x**2), show((mass+w)/x**2))
P, Q = F(3, 2), F(3, 4)
assert F(9, 8)*P*Q == F(81, 64) and P/(3*Q*Q) == F(8, 9)
print("Finite prefix and abstract oscillating example checked. No extrapolation.")
