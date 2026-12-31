from math import exp, expm1, pi, factorial
for w in (-10., -0.1, 0., 0.1, 10.):
    for plus, minus in ((1.,0.), (0.,1.), (2.,3.)):
        u, v = plus*expm1(w), minus*expm1(-w)
        sign = (w>0)-(w<0)
        assert sign*(-u+v) == -(abs(u)+abs(v))
# Gaussian radial moments outside LT in two dimensions.
a = 1/(2*pi)
for t in (1., 3., 10.):
    for L in (1., 2.):
        d = L*L*t/(4*a)
        for k in range(7):
            tail = (4*a*t)**k*factorial(k)*exp(-d)*sum(d**i/factorial(i) for i in range(k+1))
            bound = 2*exp(-d/2)*(8*a*t)**k*factorial(k)
            assert tail <= bound
print('Kato sign and two-dimensional Gaussian tail checks passed.')
