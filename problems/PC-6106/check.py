from math import pi,sqrt,floor,cos
from cmath import exp
from random import Random
rng=Random(1903)
K=0.85
G=H=1.0
for n,m in [(17,16),(29,26),(43,40)]:
    q=1/n
    a=2*pi
    x=[(j*a+r,l) for l,r in enumerate(rng.random()*a for _ in range(m)) for j in range(n)]
    p=floor(sqrt(K*K-(1/m)**2)/q)
    h=n-p
    modes=[(s,k) for s in range(-p,p+1) for k in range(1,m) if (s*q)**2+(k/m)**2<=K*K]
    proj=lambda s,k,j:sum(exp(-1j*(s*q*t+2*pi*k*l/m))*cos(q*t)**j for t,l in x)/(n*m)
    for j in range(h):
        assert max(abs(proj(s,k,j)) for s,k in modes)<1.e-11
    expected=sum(exp(-1j*(x[l*n][0]+2*pi*l/m)) for l in range(m))/m/2**h
    assert abs(proj(p,1,h)-expected)<1.e-11 and abs(expected)>1.e-8
    eta=0.5
    vals=[]
    for k in range(-m,m+1):
        if q*q+(k/m)**2<=K**2:
            v=sum(exp(2j*pi*(eta-k/m)*l) for l in range(m))/m
            vals.append((k/m,abs(v)**2))
    xx=sum(w*q*q for s,w in vals)
    yy=sum(w*s*s for s,w in vals)
    xy=sum(w*s*q for s,w in vals)
    assert abs(xx*yy-xy**2-q*q)<1.e-12
    print("n m",n,m,"first density order",h,"energy order",2*h)
