"""Rational checks for the mean-mode example in the proof."""
from fractions import Fraction as F


def H(b2):
    # t=1, total mass one, heat kernel between 1/2 and 2,
    # D < 3/2, sqrt(pi)<2, Gamma((n+1)/2)>=1/2.
    return 1 + 24 * (3*b2) / (1 - 3*b2)


def upper_exp(z):
    assert 0 <= z < 1
    return 1/(1-z)


a = F(1,10000)
A = a*a
M = H(A)
p = 1/(8*M)
D2 = H(2*A)-1
L2 = 8*D2/p
# The improved center uses variance at most M-1 and P{|Y-1| > u} <= 1/4.
u = F(1,500)
assert 4*(M-1) <= u*u
# P{gradient larger than its bound} <= 1/4. P{good} >= 1/2.
lower_H = 1-u
lip2 = 4*D2 / lower_H**2
# pi^2/8 < 5/4, Var <= pi^2/4 Lip^2 < 5/2 Lip^2
delta = F(7,1000)
assert delta**2 >= 5*lip2
for r in (1,2):
    upper = lower_H**(-r) * upper_exp(r*delta + F(5,4)*r*r*lip2)
    # zero-mode Jensen bound
    lower = 1+F(r*(r+1),2)*A
    assert upper < 1+F(r,100) and lower>1
    print("negative order", r, "lower", lower,
          "upper rounded up", F(-((-10**8 * upper)//1),10**8))
# F_0 = exp(-aG-a^2/2) has variance exp(A)-1
assert M-1-A < F(1,10**6)
print("mean-mode squared residual < 1/1000000")
print("PASS")
