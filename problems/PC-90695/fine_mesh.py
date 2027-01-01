"""Second exact check of the PC-90695 error integral. Uses only Python 3."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions for this certificate.")


def trig(x, odd, last):
    """Taylor polynomial through k=last (degree 2*last+odd)."""
    term = x if odd else Q(1)
    total = term
    for k in range(1, last + 1):
        deg = 2*k + odd
        term *= -x*x / (deg*(deg-1))
        total += term
    return total


alpha = Q(23, 20)
A = Q(169, 100)
h = Q(23, 2)
b = Q(5, 4)
den = 800
lo_pi, hi_pi = Q(2513, den), Q(2514, den)
assert trig(lo_pi, 1, 9) > 0 > trig(hi_pi, 1, 10)
assert trig(alpha, 0, 7) > 0
assert 2*(trig(alpha, 1, 8)/trig(alpha, 0, 7) + trig(alpha, 0, 8)) < A*lo_pi
assert b**3 < Q(7, 5)**2


def inverse_exp_bound(gap):
    assert b*gap > Q(3, 2)
    # Evaluate the positive degree-28 Taylor polynomial by Horner's rule.
    t = Q((b*gap*100000)//1, 100000)
    value = Q(1)
    for j in range(28, 0, -1):
        value = 1 + t*value/j
    return 1/value


grand = 0
unit = 10**11
for j in range(920, 2514):
    left, right = Q(j, den), Q(j+1, den)
    cos_u = trig(left, 0, 10)
    q = h*(trig(Q(1, 2), 0, 7) - cos_u) - 12*trig((right-Q(1, 2))/2, 1, 8)
    r = Q(11, 2)*(1-cos_u)
    excess = max(Q(0), right-lo_pi/2)
    envelope = A*(1+excess)*(right-alpha)*min(right, hi_pi/2)/2 + (A+1)*excess
    combined = (inverse_exp_bound(q)+inverse_exp_bound(r))*envelope
    assert isinstance(combined, Q)
    grand += -((-unit*combined)//1)

# Equation (2) times the two-sample density in (3).
upper = 5*(A/h + 2*4*Q(7, 5)*Q(grand, den*unit))
print("intervals", 2514-920)
print("upper bound for 5c", upper)
assert upper < Q(984, 1000)
print("5c < 0.984")
