from math import pi, sin, fsum, sqrt
n = 40000
for b in (1/3, 0.4, 0.7, 0.99):
    u2 = [b*b+(1-b*b)*sin((j+0.5)*pi/(2*n))**2 for j in range(n)]
    budget = 1.5*pi/(2*n)*fsum(1-b*b/y for y in u2)
    exponent = 3*pi/(2*n)*fsum((y-b*b)/sqrt(y) for y in u2)
    assert abs(budget-3*pi*(1-b)/4) < 2e-13
    print('B=%.8f budget=%.10f probability exponent=%.10f' % (b,budget,exponent))
