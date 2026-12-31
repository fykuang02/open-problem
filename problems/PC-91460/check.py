from fractions import Fraction as F
from math import factorial


def atan_interval(q):
    a = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(14))
    return a, a+F(1, 29*q**29)


l, u = atan_interval(5)
j, k = atan_interval(239)
scale = 10**15
p = 3141592653589793
pi_low, pi_high = F(p, scale), F(p+1, scale)
assert pi_low < 16*l-4*k < 16*u-4*j < pi_high
M = 16384
d = F(8271, 10000)
assert 27 < (2*pi_low*d)**2
# round pi to its lower endpoint. Evaluate the cosine polynomial of
# degree 30 there by integer arithmetic with common denominator.
assert pi_high**32 / factorial(32) < F(1, scale)
den = scale * 2*M
coef = [(-1)**i * (factorial(30)//factorial(2*i))*den**(30-2*i) for i in range(16)]
div = factorial(30)*den**30
# Floor rounding, Taylor truncation, and pi replacement each cost <1 unit.
# Propagate the absolute error to cos(j*x) by Chebyshev recurrence.
err = [0, 3]
for i in range(1, 4):
    err.append(2*err[i]+6+err[i-1]+1)
rows = [(8, -3, 0), (22, 25, -24), (3, 0, 4)]
totals = [0]*len(rows)
for h in range(M):
    y = ((2*h+1)*p)**2
    t = 0
    for c in reversed(coef):
        t = t*y+c
    x = min(scale, max(-scale, t*scale//div))
    cs = [scale, x]
    for m in range(3):
        cs.append(2*x*cs[-1]//scale-cs[-2])
    for j, row in enumerate(rows):
        totals[j] += abs(sum(a*(b-x) for a,b in zip(row, cs[2:])))

for row, total, cap in zip(rows, totals, ['5.28', '25.9', '4.50']):
    coeff = [-sum(row), *row]
    rounding = F(sum(abs(a)*e for a,e in zip(coeff, err[1:])), scale)
    midpoint = pi_high*sum(i*abs(a) for i,a in enumerate(coeff,1))/(4*M)
    bound = F(total, M*scale)+rounding+midpoint
    assert bound < F(cap)
    print(row, 'L1 upper bound rounded up in units of 1e-6:', 1+int(bound*10**6))
assert F(94, 3)*d > F('25.9')
assert min(2/F('2.64'), 17/(23*d+F('4.50'))) > F('.722')
print('Joint obstruction gives at least 0.722.')
