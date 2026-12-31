from fractions import Fraction as F
p = F(99994,100000)
q = (1-p)/3
z = 29
r = F(7**7,6**6)*(p/z+q*(2*z+z*z))
print('animal factor at left endpoint',float(r))
assert r < F(94,100)
assert p/(3*(1-p)) > 5000
a = F(94,100)
k = 5000
ratio = a*F(k+1,k)**4
tail = (k*k/p)*(2*k+1)**2*F(7,6)**2*a**k/(1-ratio)
print('positive derivative upper bound',float(tail))
assert tail < F(1,100)
d = 2*q - 2*p/3 - 4*q/3
print('two-step derivative at left endpoint',float(d))
assert d < -F(66,100)
