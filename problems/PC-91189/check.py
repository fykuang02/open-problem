from math import exp, pi, sqrt
for V in (10**3,10**6,10**9,10**12):
    eps=V**(-1/7)
    t=V**(17/7)
    s3=(sqrt(eps)/t)**(2/5)
    s4=(eps/t)**(1/3)
    assert abs(V*s3-1)<1e-12 and abs(V*eps*s4-1)<1e-12
    # Two disjoint pockets competing to host the only central acceptance.
    # Conditional first arrival rate = 1/t + c*eps**2.
    c=1e-8
    cost=t*c*eps**2
    assert abs(cost/(c*V**(15/7))-1)<1e-12
    print(V,'extra void exponent %.7g'%cost,'survival %.7g'%exp(-1-cost))
