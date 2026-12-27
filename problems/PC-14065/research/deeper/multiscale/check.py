"""Rational spot checks of the power balances in the accompanying note."""
from fractions import Fraction as F

for n in [F(657,1000), F(2,3)] + [F(i,10000) for i in range(6571,6667)]:
    q=n-F(1,2)
    p=(1-n)/n
    f=(1-n)/(1+3*q/2+q/p)
    rho=1-n-f
    a=1+3*f/2
    b=a+f/p
    assert F(1,2)-b*q == p*(b-a) == a-1-f/2 == f
    assert b*(1-n)<=a and b>=1 and a>=1
    assert 0<rho<F(13,100)
    assert rho<=n/3 and n*q>=(1-n)*rho
    upper=(2*n-1+f)/(F(1,2)+f)
    assert upper<n/(F(3,2)-n)
    assert upper-(6-8*n)==4*(10*n**3-29*n**2+33*n-12)/(6*n*n-13*n+9)
    if n==F(2,3):
        assert 2*rho==F(14,57) and upper==F(62,81)
        print("endpoint f, 2*rho, upper:",f,2*rho,upper)
print("all sampled power balances passed")
