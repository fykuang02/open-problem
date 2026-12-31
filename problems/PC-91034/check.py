from math import isqrt
from fractions import Fraction as F
S=10**45
def c(x):
    return x if isinstance(x,I) else I(x*S,x*S)
class I:
    def __init__(self,l,h):
        assert l<=h
        self.l,self.h=l,h
    def __add__(a,b):
        b=c(b)
        return I(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __neg__(a):return I(-a.h,-a.l)
    def __sub__(a,b):return a+(-c(b))
    def __rsub__(a,b):return c(b)+(-a)
    def __mul__(a,b):
        b=c(b)
        v=[i*j for i in (a.l,a.h) for j in (b.l,b.h)]
        return I(min(v)//S,-(-max(v)//S))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=c(b)
        assert b.l>0
        return a*I(S*S//b.h,-(-S*S//b.l))
    def root(a):return I(isqrt(a.l*S),1+isqrt(a.h*S))
def rel(x):
    assert 0<=x.l<=x.h<=3*S
    y=c(1)
    for j in range(61,1,-1):
        y=1+x*y/j
    # exprel through degree 60. Remainder < 1 unit.
    return y+I(0,1)
def exp(x):return 1+x*rel(x)
def log(x):
    z=(x-1)/(x+1)
    assert max(-z.l,z.h)*5<S
    t=z*z
    y=c(0)
    for j in range(71,0,-2):
        y=c(1)/j+t*y
    return 2*z*y+I(-1,1)
def v(x):
    a=exp((3+x)/2)
    return a*rel((1+x)/2)/((1+a)*(1+exp(2+x))*8)
def odds(x):
    p,m=v(x),v(-x)
    return (p-m)/(p+m)
a=odds(c(1))
e=(v(c(1))+v(c(-1)))/2
assert max(-a.l,a.h)*2<S
nodes=[c(0)]
for k in range(9):
    y=[((1+x)/2).root() for x in nodes]
    nodes=y+[-z for z in y]
assert len(nodes)==512
def term(x):
    b,d=a*x,odds(x)
    return ((1+b)*log((1+b)/(1+d))+(1-b)*log((1-b)/(1-d)))/(2*(1-x*x))
q=sum(term(x) for x in nodes)/len(nodes)
assert (1+F(4,100))**1024>10**17
# More precise lower bound on exp(40.96) via 1+t+t^2/2.
assert (1+F(4,100)+F(4,100)**2/2)**1024>5*10**17
err=S//10**12
u=4*e*(q+I(-err,err))
r=u*I(333043*S//10000,333044*S//10000)
def display(a):
    print(a.l*10**15//S, -(-a.h*10**15//S),"in units 1e-15")
display(u)
display(r)
assert r.l*10**11>39488263*S and r.h*10**11<39488383*S
