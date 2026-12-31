from math import cos, sin, comb
from cmath import exp
from itertools import product

# Verify both conditional characteristic functions by exhaustive parity classes.
theta = 0.38
w = theta / 2
for n in range(2,10):
    for parity in (0,1):
        law = [x for x in product([0,1],repeat=n) if sum(x)%2==parity]
        f = sum(exp(1j*theta*sum(x)) for x in law)/len(law)
        assert abs(f-exp(1j*n*w)*(cos(w)**n+(-1)**parity*(-1j*sin(w))**n))<1e-12
        for j in range(n+1):
            f = sum(exp(1j*theta*(j-2*sum(x[:j]))) for x in law)/len(law)
            assert abs(f-cos(theta)**j-(j==n)*(-1)**parity*(1j*sin(theta))**n)<1e-12
    k = 3*n
    bound = sum(comb(n,j)*abs(1-2*j/n)**k for j in range(1,n))
    assert bound <= 2*((1+exp(-2*k/n).real)**n-1)
print('matched both parity transforms at sizes 2 through 9')
