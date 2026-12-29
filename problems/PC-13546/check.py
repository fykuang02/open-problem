"""Single-qubit diagonal contamination pair. Inputs before conditioning are classical."""
from fractions import Fraction as F
from math import atanh, comb
for a in (F(1,5),F(1,10),F(1,50),F(1,100)):
    r=a/8
    t=r/(1-r)
    for sign in (-1,1):
        p=(1-sign*t)/2
        q=F(1+sign,2)
        assert (1-r)*p+r*q==F(1,2)
    assert atanh(float(t))>=float(a)/8
    print('alpha',a,'beta=1 half-gap',format(atanh(float(t)),'.9f'))
for N in (10,40,100):
    a=F(1,10); r=a/8
    tail=sum(comb(N,k)*r**k*(1-r)**(N-k) for k in range(int(N*a)+1,N+1))
    assert 2*tail < F(1,4)
    print('N',N,'TV bound',format(float(2*tail),'.9g'))
