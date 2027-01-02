"""Finite checks for the law transfer and scale estimates. No percolation simulation."""
from math import sin,cos,sqrt,pi,erfc,exp,log
from fractions import Fraction as Q

# For dimension three differentiate the full covariance twice, once in each
# of the two separate normal coordinates.  Check the 1/r^2 envelope.
def sinc(x):
    return sin(x)/x if x else 1.
def dkernel(r):
    return (sin(r)-r*cos(r))/r**3 if r else 1/3
h=0.001
err=0.
for r in [0,.1,.4,1,2,4,8,16,32,64,128]:
    est=2*(sinc(r)-sinc(sqrt(r*r+h*h)))/h**2
    err=max(err,abs(est-dkernel(r)))
    if r>=1: assert abs(dkernel(r))<=2/r**2
assert err<3e-8
print('maximum normal covariance derivative error',format(err,'.3g'))

# Exact scalar smooth mark B(y)=Phi(y) to test the sign of the
# Gaussian divergence equation and the cancellation in (3).
def phi(y):
    return erfc(-y/sqrt(2))/2
def v(y):
    return sqrt(2*pi)*exp(y*y/2)*phi(y)*phi(-y)/2
h=1e-5
worst=0
for j in range(-50,51):
    y=j/10
    dv=(v(y+h)-v(y-h))/(2*h)
    for x in (-3.,1.,2.):
        div=x*dv-x*(.5-phi(y))-y*x*v(y)
        worst=max(worst,abs(div))
assert worst<1e-8
print('max scalar Gaussian divergence error',format(worst,'.3g'))

# A separate concrete compactly bandlimited power example.  The paper
# uses Schwartz phi.  This polynomially decaying alternative checks the
# periodization with psi=(L^2-|x|^2)*sinc(x1/40)^8*sinc(x2/40)^8.
# The support in each coordinate is at most 8/40 < pi.
def sums(offset):
    a=b=0.
    for j in range(-8000,8001):
        x=j-offset
        w=sinc(x/40)**8
        a+=w
        b+=x*x*w
    return a,b
L=100.
def total(x,y):
    a,b=sums(x)
    c,d=sums(y)
    return L*L*a*c-b*c-a*d
baseline=total(0,0)
assert baseline>0
errors=[abs(total(j/13,j*j/169)/baseline-1) for j in range(13)]
assert max(errors)<1e-11
print('periodization positive, relative variation',format(max(errors),'.3g'))

# Lower bound after compensation in units of the slab width.
for i in range(101):
    paid=Q(i,400)
    assert (Q(1,4) if paid else 0)-paid >= 0
# Annular centers (units of L) after nearest grid rounding.
assert 17-10-2*Q(1,2)-4==2
assert 20-17-Q(1,2)>2
A=41**4
q=Q(1,4*A)
p=q
for n in range(1,101):
    # Use the inductive upper envelope at the previous scale.
    p=A*p*p+q*Q(1,4)*Q(2,5)**(n-1)
    assert p<=q*Q(1,2)**n
    p=q*Q(1,2)**n
print('100 exact two-annulus bounds passed, q =',q)
