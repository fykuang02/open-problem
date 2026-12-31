from cmath import exp, pi
from math import factorial

omega = exp(2j*pi/3)
for j in range(3):
    a, b = 1.2, 2.9
    u, v = 0.4+0.3j, 0.85
    direct = sum((a*u)**r*(b*v)**s/(factorial(r)*factorial(s))
                 for r in range(40) for s in range(40) if (r+s)%3==j)
    poles = sum(omega**(-2*j*i)*exp(omega**(2*i)*(a*u+b*v)) for i in range(3))/3
    print(j, f"residual {abs(direct-poles):.3e}")
    assert abs(direct-poles)<1.e-12
