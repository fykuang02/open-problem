"""Rational upper bounds, using lower/upper Taylor sums for exp."""
from fractions import Fraction as F

def lower(x):
    term = s = F(1)
    for k in range(1,61):
        term *= x/k
        s += term
    return s

def upper(x):
    assert 0 < x < 1
    return lower(x) + F(1,2**100)  # 2/61! < 2^-100

a,t,u,c=F(665,100),F(725,100),F(3,8),F(493,100)
for s,budget in [(a,F(38,10000)),(t,F(1,1000))]:
    value = c*F(2,5)/lower(s*s/8)/(s/2)
    value += (c*u)**2/2*F(1005,1000)*31*F(4,25)/lower((s/2-u)**2)
    assert value < budget
    print("bottom loss upper bound rounded up", (value*10**8).__ceil__()/10**8)
assert 32/lower(((3*a/2-u)**2-(a-u)**2)/2) < F(1,2)
tail=F(1,100000)
assert 2*31*32*F(2,5)/lower((a-u)**2/2)<tail
assert c*tail+201*(c*u*tail)**2/2<F(1,10000)
assert lower(F(28755,10000))>a/u and lower(F(3466,1000))>32
assert F(28755,10000)+F(3466,31000)+F(1,32*31)+(u/a)**2<F(2992,1000)
for n in range(2,32):
    A=(a*a+(n-1)*t*t)/n-(n-1)*a*a/(2*n)
    assert upper(F(112,10000)*(n-1))*(A+2*u*u)<a*a+2*u*u
print("30 barycenter inequalities passed")
print("remaining exponent margin", c-F(189,100)-F(2992,1000)-F(367,10000))
