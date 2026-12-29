from fractions import Fraction as F
from math import gcd
for holes in (11,19):
    n=8*(1-F(holes,100))
    assert n.denominator==25 and gcd(n.numerator,25)==1
    print('electrons per rung:',n)
def g(x):
    if x<.5 or x>3:return 0.
    if x<.9:return (x-.5)/.4
    if x>2.1:return (3-x)/.9
    return 1.
for r in (16,32,64,128,256):
    q=lambda j:g(j/r)
    assert all(q(j)==0 for j in (-1,0,1))
    for j in range(r,2*r):
        for a in (-1,0,1):
            assert q(j)+q(j+a)==2
    # Covariance 2 delta_0 - delta_1 - delta_{-1}.
    var=sum((q(j+1)-q(j))**2 for j in range(3*r+1))
    assert 3<r*var<4
    print('shell',r,'scaled model variance',round(r*var,6))
