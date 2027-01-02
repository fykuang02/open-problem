"""Outward bounds by rational interval sums. No measured data used."""
from fractions import Fraction as F
from math import isqrt,prod
N=1600
R=10**13
edges=[F(x,1000)**2 for x in (500,530,650,710,795,825,830)]
B=F(83,100)
pi_lo,pi_hi=F(314159,100000),F(314160,100000)
def root(v,upper):
    n=isqrt(v.numerator*R*R//v.denominator)
    return F(n+upper,R)
def gap(j): # j even for phase weights, odd for quartic loss integrals
    a,b=edges[j:j+2]
    fixed=[z for z in edges[:6] if z not in (a,b)]
    xs=[]
    for i in range(N+1):
        u=F(i,N)
        d=u*u+(1-u)**2
        x=a+(b-a)*u*u/d
        xs.append((x,d))
    sums=[0,0]
    for (x0,d0),(x1,d1) in zip(xs,xs[1:]):
        for high in range(2):
            x=(x0,x1)[high]
            d=(max(d0,d1),min(d0,d1))[high]
            denom=prod((x0-z if z<a else z-x1) if high else (x1-z if z<a else z-x0) for z in fixed)
            if j%2==0:
                y=4*x*x/(d*d*denom)
            else:
                y=x**5/(d*d*denom)
                if j==5:
                    y*=b-(x1 if high==0 else x0)
            sums[high]+=root(y,high)
    return tuple(v/N/((pi_lo if k else pi_hi) if j%2==0 else 1) for k,v in enumerate(sums))
def tails():
    X=B**2
    z=[a/X for a in edges[:6]]
    m=root(X**4/prod(X-a for a in edges[:6]),True)
    # t=B/u.  The integrand is increasing in u.
    q=sum(root(1/(X*prod(1-a*F(j,N)**2 for a in z)),True) for j in range(1,N+1))/N
    return m,q
bounds=[]
for j in range(6):
    bounds.append(gap(j))
    print('phase c' if j%2==0 else 'gap J',j//2+1,*(round(float(x),7) for x in bounds[-1]))
a,J1,b,J2,c,J3=bounds
m,q=tails()
r=F(31,100)*J2[0]-F(45,100)*(J1[1]+J3[1])
print('loss contrast lower, tail caps upper',float(r),float(m),float(q))
print('mass and quadratic supremum lower',float(r/m),float(r/q))
assert a[1]<F(2,5)*c[0]
assert r/m>F(36,10000) and r/q>F(11,100)
