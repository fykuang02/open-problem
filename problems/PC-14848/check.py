"""Bookkeeping checks for the pressure comparison and amplitude conversion."""
from fractions import Fraction as Q
power=Q(5,3)
assert power*(2-Q(4,5))==2
assert 1/power==Q(3,5)
for r in range(10,201):
    total=(r+4)**2
    kept=r*r
    assert Q(total-kept,total)<Q(8,r)
    assert Q(r,total)<Q(1,r)
for a in [Q(11,10),Q(101,100),Q(1001,1000)]:
    b=a/(a-1)
    assert 1/a+1/b==1
    assert (power-1)==Q(2,3)
for A in [Q(1,8),Q(1,2),Q(7,5)]:
    # If 2A is the cube of r then H/P_* is r^5.
    r=A
    H_ratio=r**5
    thermal_amplitude=r**3/2
    assert H_ratio**3==(2*thermal_amplitude)**5
print("collar cost and discarded area checked for 191 sizes")
print("pressure, mixing and thermal exponents agree")
