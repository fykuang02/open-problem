"""Finite rational implication from Eq. S35 in Lu (arXiv:2611.11049)."""
from fractions import Fraction as Q
from math import factorial

def f(x):
    assert 0<=x and x*x<6
    return x*x/(6-x*x)

def G(v,u):
    return (1+v)**2*(1+u)-1

def ceil(x):
    d=10**160
    return Q(-(-x.numerator*d//x.denominator),d)

def rate_test(z,t,alpha=Q(4,25)):
    # Certify z exp(4t/25)<1 by Taylor and a geometric tail.
    p=alpha*t/512
    assert 0<p<1
    upper=sum(p**i/factorial(i) for i in range(13))+p**13/factorial(13)/(1-p/14)
    assert z*upper**512<1

x=Q(181521,818479)
y=Q(47916,952084)
t0=Q(49,4)
w=G(y,x)
z=Q(340,1000)
assert (1+z)**36 >= (1+x)**50*(1+f(w))**25
for a in (w,z):
    assert a<1
    rate_test(a/6,t0)
print("36 to 72 and 72 to 100 at t0: upper defects",float(w),float(z))
u=ceil(f(z))
v=Q(117,1000)
assert (v/6)**36 >= (w/6)**50/(1-w*w/6)**25
t=2*t0
print("i | u=p(2n,t) | v=q(n,t) | interpolation B [bounds]")
for i in range(6):
    new_v=f(G(v,u))
    b=G(u,new_v)
    assert b<1
    rate_test(b/6,t)
    print(i,*["%.7g"%float(a) for a in (u,v,b)])
    u=ceil(f(b))
    v=ceil(new_v)
    t*=2

r=max(u,v*v)
assert r<Q(1,100)
rate_test(2*r,t)
print("tail at step 6: r <=",float(r),"t =",t)
e=Q(1,10)
assert G(e,e*e)<Q(223,1000)
assert f(Q(223,1000))<Q(85,10000)
assert G(e**2,Q(85,10000))<3*e**2
assert f(3*e**2)<2*e**4
print("All rational comparisons imply gap > 4/25 for even L >= 36 under (S35) and both multiplicity bounds.")


# General rectangular input Z(n,t)^4 / Z(2n,2t) <= 3/2.
u=Q(1,2)
a=u
print("Universal rectangle test. k, B_k bound")
rate_test(a/3,Q(1),Q(3,10))
for k in range(6):
    v=ceil(f(a))
    B=G(u,v)
    print(k,float(B))
    rate_test(B/3,Q(2**k),Q(3,10))
    u=ceil(f(B))
    a=G(v,u)
r=max(u,v*v)
assert r<Q(1,100)
rate_test(2*r,Q(64),Q(3,10))
print("tail at step 6: r <=",float(r))
print("If the rectangular ratio is at most 3/2 then all later even rings have gap > 3/(10t).")
