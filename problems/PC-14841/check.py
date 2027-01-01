"""Exact margins in the moving triangle argument and the flux split."""
from fractions import Fraction as F

assert F(11,10)-F(1,5) == F(9,10) < 1
for k in (1, 2, 5, 20, 50):
    h = F(1,10**k)
    # For r <= 1/5 the free-point polynomial is bounded by
    # -(3/5) r + (21/10) h. Test its largest value for r >= 4 h.
    assert -F(3,5)*4*h + F(21,10)*h < 0
    # T_star here means pi T / core_volume.
    T_star = 1/(64*h*h)
    escape_fraction = 16*T_star*h*h
    assert 1-2*escape_fraction == F(1,2)
    print("h=10^(-%d)" % k, "flux bound/core", escape_fraction)
