"""Independent piecewise-constant-drive check, pure Python 3."""
from cmath import exp, sqrt, cosh, sinh
from math import pi, cos
T, A, a, b, e0, eta, g = .5, .9, .7, .31, .13, .02, .17

def product(x,y):
    A,B,C,D=x
    E,F,G,H=y
    return A*E+B*G,A*F+B*H,C*E+D*G,C*F+D*H

def half(E,s):
    u,v=-1j*E,-a-1j*b
    p=(u+v)/2
    r=(u-v)/2
    t=T/2
    z=sqrt(r*r-s*s)
    w=exp(p*t)
    j=w*sinh(z*t)/z
    h=w*cosh(z*t)
    return h+r*j,-1j*s*j,-1j*s*j,h-r*j

def response(E,s,n):
    x=product(half(E-A,s),half(E+A,s))
    y=(1,0,0,1)
    while n:
        if n&1:
            y=product(y,x)
        x=product(x,x)
        n>>=1
    return y[0]

def R(E):
    # Fourier transform of the triangular phase via two elementary integrals
    def segment(d):
        return (exp(1j*d*T/2)-1)/(1j*d)
    out=0
    for m in range(-500,501):
        w=2*pi*m/T
        c=(segment(w-A)+exp(1j*(w-A)*T/2)*segment(w+A))/T
        out+=abs(c)**2*a/(a*a+(b-E-w)**2)
    return out

D=2*g*g*R(e0)
print("predicted D %.12g"%D)
for k in [.04,.02,.01]:
    n=50000
    l=2-2*cos(k)
    x=response(e0+eta*l*l/2,g*l**.5,n)
    from math import log
    print("k %.3g   apparent D %.12g"%(k,-2*log(abs(x))/(n*T*k*k)))
N=16384
for n in [200,2000,20000,200000]:
    q=0
    for j in range(N//2+1):
        l=2-2*cos(2*pi*j/N)
        s=g*l**.5
        x,y=(response(e0+h*eta*l*l/2,s,n) for h in (1,-1))
        q+=(1 if j in (0,N//2) else 2)*(x.conjugate()*y).real
    scaled=(q/N)*(4*pi*D*n*T)**.5
    print("periods %6d   scaled charge %.12g"%(n,scaled))
assert abs(scaled-1)<1e-4
