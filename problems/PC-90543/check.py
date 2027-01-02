"""Rational check of the doubled-mode certificate and low-level counts."""
from fractions import Fraction as Q
from itertools import product
from math import comb

a,b,c,d,e = Q(11,10),-Q(2371,1600),Q(6547,9600),-Q(11,96),Q(7,384)
gap=c-b*b/(4*a)-d*d/(4*e)
assert gap>0
print("two-square slack",gap)
for t in map(Q, range(5)):
    h=Q(5,4)-Q(29,20)/(t+2)
    div=2*h+2*t*Q(29,20)/(t+2)**2
    grad=t*(t+4)**2/(t+2)**3+4*t/(t+2)
    v=(Q(11,8)*(2*div-t*h*h-2)-grad+Q(13,6)*t*t/(t+2))*(t+2)**3
    assert v==a+t*(b+t*(c+t*(d+t*e)))
x=Q(407,50)
assert Q(13,6)**2*(1+2*x)==16+8*x
for x in [Q(1),Q(5,2),Q(5),Q(200)]:
    shell=[sum(j*j for j in z) for z in product(range(-2,3),repeat=3)]
    extra=sum(p>1 and p*p+2*x*p<=4*(1+2*x) for p in shell)
    total=comb(8,6)+extra
    print("b/P_*, states up to twice first frequency",x,total)
    assert total==(40 if x<Q(5,2) else 48)
