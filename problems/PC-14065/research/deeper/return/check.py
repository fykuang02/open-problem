"""Certified short-time transfer from a finite prefix, standard library only."""
from fractions import Fraction as F
from math import factorial, prod
from pathlib import Path

data=(Path(__file__).resolve().parents[2]/"further"/"jacobi_output.txt").read_text(encoding="utf8")
b2=[F(0)]+[F(z.split()[2])/F(z.split()[4]) for z in data.splitlines() if z.startswith("b^2 ")]
assert len(b2)==13
m0=F(1,8)

def apply(v):
    # The matrix similar to J has ones below and b_i^2 above the diagonal.
    return [(v[i-1] if i else 0)+(b2[i+1]*v[i+1] if i+1<len(v) else 0)
            for i in range(len(v))]

def inner(a,b):
    g=F(1)
    total=F(0)
    for k,(q,w) in enumerate(zip(a,b)):
        if k:
            g*=b2[k]
        total+=g*q*w
    return total

def test_odd(n):
    d=2*n
    a=[F(0)]*d
    a[1]=1/b2[1]
    for k in range(1,n):
        a[2*k+1]=-a[2*k-1]/b2[2*k+1]
    e=[F(1)]+[F(0)]*(d-1)
    assert apply(a)==e
    w=F(1)
    x=F(0)
    for k in range(n):
        x+=1/(w*b2[2*k+1])
        w*=b2[2*k+1]/b2[2*k+2]
    assert inner(a,a)==x
    v=a
    u=e
    for i in range(2*d):
        v=apply(apply(v))
        assert inner(a,v)==u[0]
        u=apply(apply(u))

def interval(n,t,K=64):
    # Bound the finite cosine remainder via ||J_n|| <= 2 max b_j.
    # The Hermite error accounts for the entire omitted tail.
    mu=[F(1)]+[F(0)]*(n-1)
    y=F(0)
    for k in range(K):
        y+=2*m0*(-1)**k*t**(2*k+2)*mu[0]/factorial(2*k+2)
        mu=apply(apply(mu))
    ef=2*m0*t**(2*K+2)*(4*max(b2[1:n]))**K/factorial(2*K+2)
    eg=2*m0*t**(2*n+2)*prod(b2[1:n+1])/factorial(2*n+2)
    assert ef<F(1,10**12)
    return y-ef-eg,y+ef+eg

def fmt(x,up=False):
    unit=10**10
    v=-((-x*unit)//1) if up else x*unit//1
    return f"{v//unit}.{v%unit:010d}"

for n in range(1,7):
    test_odd(n)
print("Odd inverse and even-moment identities at N = 2,4,...,12 passed.")
print("N=12. Bounds on V(t) using only exact rational operations.")
for t in [F(1),F(2),F(5,2),F(3),F(7,2),F(4),F(9,2),F(5)]:
    lo,hi=interval(12,t)
    assert lo>0
    print(str(t).rjust(4),fmt(lo),fmt(hi,True))
