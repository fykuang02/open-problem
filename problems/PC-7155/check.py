"""Checks of half-angle charts and the linearized collision identity."""
from math import sin,cos,acos,pi,log
from scipy.optimize import brentq
from scipy.integrate import quad
import sympy as sp

def q(x,y):
    return (sin(x)+sin(y))/(2*cos((x+y)/2))

def end(x):
    def g(y):
        t=pi-x-y
        return 4*sin(t/2)*sin(t/4+y/2)**2-2*sin(y)
    return brentq(g,0,pi-x,xtol=1e-25)

def I(x):
    b=end(x)
    # y=b(1-u^2) regularizes the coalescing pair.
    def density(u):
        y=b*(1-u*u)
        # Use the exact root identity at b to avoid subtracting 1-q^2.
        d=b*u*u
        minus=4*sin((2*x+y+b)/4)*sin(d/4)+2*cos((b+y)/2)*sin(d/2)
        plus=2*cos((x+y)/2)+sin(x)+sin(y)
        return 4*b*u/(minus*plus)**.5
    return quad(density,0,1,epsabs=2.e-6,epsrel=2.e-6)[0]

for x in (1.e-5,.01,.15,.57,pi/2,2.2,2.9,pi-.01):
    b=end(x)
    for i in range(1,100):
        y=b*i/100
        u=acos(q(x,y))
        z=(x+y+pi)/2-u
        w=(x+y+pi)/2+u
        assert 0<z<w<pi
        assert abs(z+w-x-y-pi)<1.e-12
        assert abs(sin(x)+sin(y)-sin(z)-sin(w))<1.e-12
        assert abs(cos(z)-cos(w)-2*cos((x+y)/2)*sin(u))<1.e-12
        assert cos(y)!=cos(z) and cos(y)!=cos(w)
        if x<pi/2 and y<pi/2:assert w>pi/2
print("792 nontrivial branch and Jacobian checks passed")
for x in [1.e-2,1.e-3,1.e-4]:
    print("angle",x,"gap/x^(1/3)",round((pi-x-end(x))/x**(1/3),6),
          "weighted row",round(sin(x)*(I(x)+I(pi-x)),7))

a,b,c=sp.symbols('a b c')
w=(a,b,c,a+b-c)
h=sp.symbols('h0:4')
T,e=sp.symbols('T e')
t=[T+e*y for y in h]
s=(1,1,-1,-1)
Q=a*sum(s[i]*w[i]*sp.prod(t[j] for j in range(4) if i!=j) for i in range(4))
assert sp.expand(Q.subs(e,0))==0
assert sp.expand(Q.diff(e).subs(e,0)+a*T**2*sum(k*y*u for k,y,u in zip(s,w,h)))==0
print("uniform equilibrium and linearization verified")
