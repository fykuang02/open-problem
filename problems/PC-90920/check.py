"""Interpolate by the moment equations independently of the binomial formula."""
from fractions import Fraction as F
from math import sin, cos, comb, pi, prod
from itertools import product

for r in range(1,9):
    nodes = [F(2*i+1,2) for i in range(r)]
    weights = [prod((b*b/(b*b-a*a) for b in nodes if b!=a),start=F(1)) for a in nodes]
    for j in range(r+1):
        val = sum(w*a**(2*j) for a,w in zip(nodes,weights))
        if j < r:
            assert val == int(j==0)
        else:
            assert val == (-1)**(r-1)*prod(a*a for a in nodes)
    def symbol(p):
        return sum(float(w)*cos(float(a)*p) for a,w in zip(nodes,weights))
    for i in range(1025):
        p = pi*i/1024
        h = cos(p/2)*sum(comb(2*j,j)*(sin(p/2)**2/4)**j for j in range(r))
        assert abs(symbol(p)-h)<4e-15
    for q in product(range(17),repeat=3):
        s = prod(symbol(x*pi/16) for x in q)
        assert -1e-14 <= s <= 1+1e-14
        assert (1-s)/(1+s) <= sum(sin(x*pi/32)**(2*r) for x in q)+1e-14
    # Positive tail avoids cancellation when the multiplier rounds to 1.
    loss = cos(pi/32)*sum(comb(2*j,j)*(sin(pi/32)**2/4)**j for j in range(r,r+20))
    assert abs(1-symbol(pi/16)-loss)<2e-15
    print(r, 'moments passed, fundamental axial leakage at L=32 %.6g'%(loss/(2-loss)))
print('8 exact stencil orders, 8200 one-dimensional and 39304 cubic modes checked')
