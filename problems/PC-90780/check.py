from fractions import Fraction as F
from math import atan
m0 = 1-F(6250,65536)
assert m0*m0*65536 > 8*6250
print("uniform improvement of term inside square exceeds 8")
for u in (0, 10, 10000, 1000000):
    b = 65536+8*u
    M = 6250*b
    m = 1-F(6250,b)
    a = F(1,2)
    eta2 = M
    q = min(1,(1+a*a/eta2)/(1+u*u*m*m/(M+eta2)))
    assert u == 0 or q < 1
    print("Gamma=1, a=1/2, u, cap, current bound",u,float(q),2*float(q)*atan(float(a/q)))
for a in (F(1,4),F(3),F(1000)):
    u = F(1)
    b = 65536+8*u
    M,m = 6250*b,1-F(6250,b)
    # A rational lower approximation to rho via integer bisection.
    from math import isqrt
    rr = max(F(0),a*a-u*u*m*m/2)
    rho = F(isqrt(int(rr*10**12)),10**6)
    eta = F(10**7)
    excess = eta**2*u*u*m*m/(M+eta**2)+max(0,rho-u*u/(2*eta))**2/(1+u*u/eta**2)-a*a
    assert excess > 0
    print("a, lower bound on D-eta^2-a^2",float(a),float(excess))
