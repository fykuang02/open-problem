"""Exact checks of identities used in the quantitative estimate. No simulation."""
from fractions import Fraction as Q
import math
j=Q(3,2)
for T,R,k0 in [(1,j,1),(4,3,4)]:
    assert R**2==j**2*T and 2*R==T+2 and k0*j**2==R**2
    # Frozen equilibrium stiffness and the active outer-piece stiffness
    y=j**2/R
    assert (2*R**2-R**2)/j**2==j**2/y**2==k0
    for r in (Q(1,4),Q(5,4),Q(7,4),Q(9,2)):
        assert r+j**2*T/r-T-2==(r-R)**2/r
        for beta in (Q(-2,7), Q(1,5)):
            assert (r-R)**2/r-2*beta*(r-R)+r*beta**2==(r-R-r*beta)**2/r
print("Endpoint stiffness, loss, and signed deduction identities hold on test inputs.")
# On each side of 1 the positive square root is monotone until its outer well.
lo,hi=Q(90,100),Q(104,100)
gap=min(2*lo-j/lo,j/hi-hi)
assert gap==Q(2,15)>Q(13,100)
assert Q(1,100)*(Q(13,100)-Q(5,100))**2>Q(2,10**6)
assert 1/hi**3*j**2-4*hi>-5 and 1/lo**3*j**2-lo<5
print("Central stop: minimum frozen square root",gap,"and positive margin over the quoted action excess.")
S=math.sqrt(4/3)+math.sqrt(2/3)
# These endpoints are input from the published estimate, not recertified here.
for A in [.17667599875005,.17667599875006]:
    B=(A/(2*S))**(2/3)
    L=S*math.sqrt(B)
    assert math.isclose(B/3+A/(3*L),B,rel_tol=1e-13)
    assert math.isclose(4*S*B**1.5/A,2,rel_tol=1e-13)
    print(f"A input {A:.14f}, B {B:.15f}, dual mass {4*S*B**1.5/A:.12f}")
