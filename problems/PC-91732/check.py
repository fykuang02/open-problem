"""Small deterministic checks of the bounds used in the proof."""
from math import acosh, exp, log, sinh, cosh, ceil, floor

a, R = .95, 1.1
u, v = acosh(R), acosh(1/a)
m, rho = exp(u-v), exp(2*u)
alpha = (u-v)/(2*u)
q = 1/alpha
print("alpha, q, m, rho, weighted norm bound", alpha, q, m, rho, a*cosh(log(m)/2))
assert a*cosh(log(m)/2)<1
for d in (8, 11, 100, 100000):
    r = q+1/d
    theta = 1-2/r
    p = a/d
    b = theta*sinh(theta*u)/sinh(u)
    c = cosh(theta*u)-R*b
    assert b>.5 and 1-p*p+a*R*p-a*cosh(theta*u)>0 and r<8
    assert 2*a*u*sinh(theta*u)/q**2 < .02
    for j in range(20001):
        x = j/2000
        gap = b + (c-cosh(theta*x))/cosh(x)
        assert gap >= -1e-12
        if x<u/2 or x>2*u:
            assert gap>1e-6
        else:
            assert gap+(cosh(theta*x)-cosh((1-2/(r-1))*x))/cosh(x)>1e-6
print("tangent tests passed")
for d in (100, 201, 1000, 10000):
    F = floor(d*exp(u)/2)-4
    n = 2*d
    for j in range(14):
        N = ceil(n*rho)
        backward = ceil(n*F/N)
        assert F<N and backward<=d*exp(-u)/2 and floor(n*F/N)>=d*exp(-u)/2-5
        assert F+backward<=R*d and F*exp(-u)+backward*exp(u)<=d
        n=N
    ap=a*(1-18/d)
    vp=acosh(1/ap)
    det0,det1=1.,1.
    for h in range(31):
        corner = (ap/2)**h/det1
        formula = 2*sinh(vp)/(ap*sinh((h+2)*vp))
        assert abs(corner/formula-1)<1e-12
        det0,det1=det1,det1-det0*(ap/2)**2
    print("d, normalized corner at h=30",d,formula*exp(30*v))
