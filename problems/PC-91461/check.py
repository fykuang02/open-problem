from math import cosh,sinh,exp
# A = [ -2, -i/2 ; -i/2, 0 ] on a single occupied vector
def evolve(t, v):
    z=0.75**0.5
    a,b=v
    c=cosh(z*t)
    s=sinh(z*t)/z
    return (exp(-t)*(c*a+s*(-a-.5j*b)),exp(-t)*(c*b+s*(b-.5j*a)))
def norm2(v):
    return sum(abs(a)**2 for a in v)
from math import log
for t in (0.15,1.4,4.1):
    v=(1j,1.)
    x=evolve(t,v)
    h=1.e-5
    diff=(log(norm2(evolve(t+h,v)))-log(norm2(evolve(t-h,v))))/(2*h)
    expected=-4*abs(x[0])**2/norm2(x)
    assert abs(diff-expected)<1.e-8
    for u in (-0.12,.03,.4):
        y=evolve(t+u,v)
        w=evolve(u,[a/norm2(x)**.5 for a in x])
        assert abs(abs(y[0])**2/norm2(y)-abs(w[0])**2/norm2(w))<1.e-12
print("Three derivative and nine translated projection checks passed")
