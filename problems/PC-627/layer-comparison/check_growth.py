from fractions import Fraction as F
from math import factorial

def verify(condition):
    if not condition:
        raise ArithmeticError("inequality failed")

def below_exp(x):
    verify(x > 0)
    return sum(x**n / factorial(n) for n in range(13))

eps, a = F(1, 100000), F(1, 30)
A, t = a + eps, (a - eps) / 2
v, b = (1 + eps) / (1 + eps + t), F(56, 1000)
linear = b * (1 - eps + t) - A * (v + 1)
constant = t * (b * (1 - eps) - A * v)
verify(b > 0 and linear**2 < 4 * b * constant)

h, r = F(3, 10), F(905, 1000)
eh, e1 = F(74082, 100000), F(36788, 100000)
verify(eh * below_exp(h) > 1 and e1 * below_exp(F(1)) > 1)
verify(r * below_exp(F(1, 10) - eps) > 1)
verify(below_exp(F(9, 10) - eps) > 2)
q, u = F(359, 1000), a - eps
slab = 1 - (1 + eps) * ((1 - u) * eh + u * e1) - b
verify(e1 < eh and slab > q * (2 * h + eps))

x, y = F(98805, 100000), F(7144, 10000)
verify(x**49 < F(8, 9)**5 and y**49 < F(1, 27)**5)
verify(r * x + (1 - r) * y / (1 - q) > 1)
print("growth inequalities verified")
