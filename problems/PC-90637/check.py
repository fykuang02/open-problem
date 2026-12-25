"""Exact rational certificate. Python 3 standard library only."""
from fractions import Fraction as Q

def bounds(q, k=5):
    q=Q(q)
    scale=10**14
    lo,hi=0,scale
    while hi**k*q.denominator <= scale**k*q.numerator:
        hi*=2
    while hi-lo>1:
        mid=(hi+lo)//2
        if mid**k*q.denominator<=scale**k*q.numerator:
            lo=mid
        else:
            hi=mid
    return Q(lo,scale),Q(hi,scale)

def f_bounds(x):
    a,b=bounds(1+x)
    c,d=bounds(abs(1-x))
    if x<=1: return (a+c)/2,(b+d)/2
    return (a-d)/2,(b-c)/2

# Lower Riemann sum in level space.
grid=list(map(Q,["0.8","1","1.1","1.5","2","3","5","10","40","200"]))
coef=Q(0)
previous=Q(0)
for x in grid:
    gap=f_bounds(previous)[0]-f_bounds(x)[1]
    assert gap>0
    coef+=gap/bounds(x)[1]
    previous=x
assert coef>Q(941,1000)
print("Layer coefficient exceeds 0.941.")
# The cap 1-2^(-4/5) does not bind at the reference pole.
assert bounds(Q(1,16))[1]<Q(575,1000)
assert bounds(1/(45**2*grid[0]))[1]<Q(425,1000)
assert bounds(8**4)[1]/10<Q(54,100)
assert bounds(3**4)[1]/5<Q(49,100)
assert bounds(Q(1,2))[1]+Q(54,100)<Q(149,100)
assert bounds(Q(1,4))[0]>Q(75,100)
# Hölder constant for matched radii.
pair=(1+bounds(Q(49,100)**5,4)[1])/2
assert pair**4<Q(76,100)**5
# Net two-step gain and walk summability.
loss=Q(941,1000)/bounds(45**2)[1]
assert loss>Q(205,1000)
assert Q(941,1000)/bounds(45**2)[0]<Q(206,1000)
ratio=(5*Q(4712,1000))**2*Q(795,1000)/bounds(45**8)[0]
assert ratio<Q(9991,10000)
print("One pair retains at most 0.795.")
print("Squared asymptotic walk ratio strictly below 0.9991.")
