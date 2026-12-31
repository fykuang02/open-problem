from fractions import Fraction as F
from math import factorial

# Classical bounds 3.14159 < pi < 355/113
pi_min = F('3.14159')
pi_max = F(355, 113)
h = F('.075')
theta = F('.053')
eps2 = F(1, 10**7)
sec_bound = F('13.4')
assert (h - h**3/6)*sec_bound > 1
assert sum(F('3.3')**k/factorial(k) for k in range(16)) > 2*sec_bound
rinv = F('.708')
rt = F('1.415')
rp = F('1.773')
assert 2*rinv**2 > 1 and rt**2 > 2 and rp**2 > pi_max
assert 5*rinv + rp < F('5.35')
assert 3*rinv + F('5.35') < F('7.5')
dist = rp+rt*((rinv+F('7.5'))*sec_bound+2*rinv*F('3.3'))
assert dist < 165 and 165**2*eps2 < (theta-theta**3/24)**2
print('Exchange window distance < 165 times epsilon.')
L = F('1.827')
assert pi_max/2+eps2+2*h+2*theta < L
Z2 = (L*L-(pi_min/2)**2)/3
assert Z2 < F('.55')**2 and 1-Z2/2 > F('.85')
d = F('.343')
assert 3*(pi_min/2)**2*d*d > L*L-(pi_min/2)**2
left = (pi_min-L)/2*(1-d*d/2)
assert left > theta
assert (left-theta)**2 > F(3, 4)*(L*d)**2
print('The middle arc inequality fails even at duration', L)
