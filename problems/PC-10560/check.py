"""Exact arithmetic for the hyperhoneycomb bound. No external data."""
from math import prod, factorial
from itertools import product
from fractions import Fraction as F


def choose(x,n):
    return prod(x-j for j in range(n))/factorial(n)


def loss(k):
    num = 0
    for a in product(range(k+1),repeat=4):
        if sum(a)!=k or sum(x>0 for x in a)<3:
            continue
        count = factorial(k)//prod(factorial(z) for z in a)
        num += 2*a[1]*a[2]*count**2
    return num,4*num*abs(choose(F(1,2),2*k))/(4*k-3)


def avg(h,n):
    c = F(h,n)
    return (1-c)*choose(h+F(1,2),n)+c*choose(h-F(1,2),n)


if __name__=='__main__':
    for k in range(3,24):
        C = abs(choose(F(1,2),2*k))/(4*k-3)
        for h in range(1,k+1):
            assert avg(h,2*k)==choose(h+F(1,2),2*k)/(2*h+1)
            assert abs(avg(h,2*k))<=C
    assert 2*12*avg(1,6)==F(7,128)
    U = F(1,25)
    loss0 = 0
    for k in [4,5,6]:
        num,coef = loss(k)
        print('k',k,'count',num,'loss coefficient',coef)
        loss0 += coef*U**(2*k-6)
    assert abs(choose(F(1,2),14))<=F(1,100)
    tail = F(2*49*16**7,100*25)*U**8/(1-32*U**2)
    thermal = F(18*64**3,2**44)/(1-128*U**2)
    print('loss through k=6, tail, thermal',*[f'{float(x):.10f}' for x in (loss0,tail,thermal)])
    assert loss0+tail+thermal+F(1,10000)<F(7,256)
    print('reserve for winding >= 0.0001; tension coefficient >= 7/256')
    for j in (1,2,10,100):
        a = 1./j**2
        # b*s = log(8/a) ensures the strict weighted-walk test.
        import math
        x=math.exp(-math.log(8/a))
        y=math.exp(-a*math.log(8/a))
        assert x+y+3*x*y<1
        print('strong/weak',j,'transition polynomial',f'{x+y+3*x*y:.7f}')
