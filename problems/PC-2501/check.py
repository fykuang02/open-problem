import numpy as np
from scipy.integrate import quad
from math import exp,cos,pi,acos,acosh,cosh,sin
D=0.4
b=exp(-4*D)
def y(x):
    return (2*x-1-b)/(1-b)
def trial(x0,N):
    y0=y(x0)
    def G(u):
        return (N+1)*np.sinc((N+1)*u/(2*pi))**2/np.sinc(u/(2*pi))**2 if abs(u-2*pi)>1.e-10 else N+1
    def P(t):
        if x0<b:
            return (-1)**N*cos(N*t)/cosh(N*acosh(-y0))
        a=acos(min(1,max(-1,y0)))
        return (G(t-a)+G(t+a))/(N+1+G(2*a))
    def test(k):
        x=exp(-2*D*(1-cos(k)))
        return x*((1-cos(k))/2)**2*abs(P(acos(min(1,max(-1,y(x))))))/pi
    pts=[acos(min(1,max(-1,1+np.log((1+b+(1-b)*cos((j+.5)*pi/N))/2)/(2*D)))) for j in range(N)]
    z=quad(test,0,pi,points=pts,epsabs=1e-22,epsrel=1e-9,limit=600)[0]
    scale=cosh(N*acosh(-y0)) if x0<b else N+1
    return z*scale
for x0 in (0.1,b,0.6):
    vals=[trial(x0,n) for n in (12,24,48,96)]
    print('x0 %.6f'%x0,'scaled integral',*(round(z,6) for z in vals))
    assert min(vals)>1.e-3 and max(vals)<4
