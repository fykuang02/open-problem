from math import exp,log,pi
from scipy.integrate import quad
# d=pi/2, kappa=1, Delta n=1. Integrating along a stripe:
# int V(h,y)dy = (2*pi/d) sum exp(-(2j+1)|h|)/(2j+1).
from scipy.special import zeta
d=pi/2
sc=7*zeta(3,1)*d*d/pi**2
for f in (.25,.5):
    for ell in (10.,100.,1000.):
        w=ell+3*log(ell)
        a=w/f
        def deficit(y):
            h=w+y
            u=h%a
            return 2*(h-min(w,u,a-u))/a
        def integrand(y):
            return deficit(y)*sum(exp(-y-2*j*(w+y))/(2*j+1) for j in range(6))
        # shift by w and scale out exp(-ell) to avoid underflow
        correction=ell*pi/d/sc*exp(ell-w)*quad(integrand,0,60,epsabs=1e-13)[0]
        E=-2*ell/a+correction
        assert -2*f<E<0
        print('fraction',f,'scale',int(ell),'scaled excess',round(E,6))
