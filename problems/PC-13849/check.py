"""Check strain integration, turnover signs and exponent coupling."""
import numpy as np
from math import sqrt, exp, log
nodes, weights = np.polynomial.legendre.leggauss(144)
def J(g, q):
    return 0.5*g*(weights@np.exp(-(0.5*g*(nodes+1))**q))
def B(g,q):
    return J(g,q)*q*g**(q-1)*exp(g**q)
def invert(f,s):
    lo,hi=0.,2.
    assert f(hi)>s
    for _ in range(65):
        x=(lo+hi)/2
        if f(x)>s: hi=x
        else: lo=x
    return (lo+hi)/2
def H(t,w):
    return 2*t/(sqrt(t+w)+sqrt(w))
for q in [1.5,2.,3.]:
    tab=[]
    for w in (10.,100.,1e6,1e9):
        T=1.
        g=invert(lambda x:B(x,q), H(T,w)/(2*sqrt(w+T)))
        h=J(g,q)/H(T,w)
        assert h<J(1.,q)/H(T,w)
        def eta(t):
            gam=invert(lambda x:J(x,q), h*H(t,w))
            return sqrt(w+t)*exp(-gam**q)
        if w<=100:
            assert eta(.9)<eta(1.)>eta(1.1)
        tab.append(h)
    slope=log(tab[-1]/tab[-2])/log(1e3)
    assert abs(slope-(.5-1/q))<1e-5
    print("shape",q,"turnover drives",tab,"age slope",slope)
for beta in (.25,.5,.8):
    m,w,z,c=2.4,17.,.41,1.2
    d=1-beta
    def tf(w,z):
        return (w**d+d*c/z**m)**(1/d)-w
    eps=1e-5
    e=exp(eps)
    p=log(tf(w*e,z)/tf(w/e,z))/(2*eps)
    alpha=log(tf(w,z/e)/tf(w,z*e))/(2*eps)
    assert abs(p+d*alpha/m-1)<1e-8
    print("beta, p, alpha",beta,p,alpha)
