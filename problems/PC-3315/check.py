from math import exp,log,factorial,sqrt,comb
from fractions import Fraction as F
def moment(m,k):
    if not m: return int(k==0)
    return sum(comb(k,j)**2*moment(m-1,j) for j in range(k+1))
for m,j,b in [(5,1,F(16,45)),(4,1,F(1,7)),(3,2,F(4,71))]:
    assert F((moment(m,j)-(6-m)*moment(m,j-1))**2,moment(m,2*j))==b
M=10**4
eta=1e-8
p=lambda j,x:exp(-x)*x**j/factorial(j)
d=2*(eta+2*32*eta/(1-eta))+eta*(1/(1-eta)+(sqrt(32)+sqrt(eta))**2/(1-eta)**2)+1e-8+1e-12
assert d<1.7e-6
A=exp(50/M)*sum((1-j/6)*p(j,10) for j in range(6))
B=(1-10/M)*exp(-50/(M-10))*sum(y*p(j,10) for j,y in enumerate([1,16/45,1/7,4/71]))
assert A<.01843 and B>.000951
lo=.5+B/2-A*A-5*d
ptail=exp(160/M)*sum(p(j,32) for j in range(6))
hi=.5+ptail/2+5*d
assert ptail<5e-9 and hi<.50001 and lo>.50012
print('A upper, B lower, TV upper, variance bounds',A,B,d,lo,hi)
u=log(1.5)
for x in (u,u*u/log(9/8),32):
    z=2*u-u*u/x
    l=exp(-z-z*z/(2*(M-z)))
    r=exp(-z)
    mid=(l+r)/2
    low=mid*(1-mid)-(r-l)/2-5*d
    high=mid*(1-mid)+(r-l)/2+5*d
    assert low>.2499 if u<x<32 else high<.248
    print('positional',x,low,high)
