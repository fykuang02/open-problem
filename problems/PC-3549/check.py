"""Independent finite checks of the algebra and limiting orbit formulas."""
from fractions import Fraction as F
from math import comb, cosh, sinh, sin, tanh, pi, exp
from cmath import exp as cexp
from itertools import product
from collections import defaultdict


# Use unnormalized spin states |k> with S+ |k>=(2s-k)|k+1>.
def step(v,op):
    out=defaultdict(F)
    for (i,j),c in v.items():
        for a,k in enumerate((i,j)):
            if op=='z':
                out[i,j]+=c*(k-s)
                continue
            for d in (1,-1):
                if (d==1 and op=='-') or (d==-1 and op=='+'):
                    continue
                scale=F(2*s-k if d==1 else k)
                if scale:
                    u=(i+d,j) if a==0 else (i,j+d)
                    out[u]+=c*scale
    return {k:x for k,x in out.items() if x}


def square(k):
    return (2*s-k)*(k+1)+k*(2*s-k+1)


if not __debug__:
    raise RuntimeError("Run without -O")
for s in range(1,13):
    n=2*s
    r=1+F(1,100*s)
    # In this convention the squared norm of a basis vector is 1/binom(n,k).
    dark={(k,n-k):(-1)**k*comb(n,k)*r**(k-s) for k in range(n+1)}
    v={(i,j):c*r**(s-i) for (i,j),c in dark.items()}
    for op in ('+','-','z'):
        assert not step(v,op)
    assert all(square(i)==square(j) for i,j in v)
    # Compare the coherent amplitude polynomial with the determinant power.
    for a,b,c,d in [(1,2,3,-4),(3,1,0,5),(1,0,0,1),(0,-2,3,1)]:
        amp=sum(u*a**(n-i)*b**i*c**(n-j)*d**j for (i,j),u in dark.items())
        assert amp==r**(-s)*(a*d-r*b*c)**n
    for observable in (lambda i,j:i+j-n,lambda i,j:square(i)-square(j)):
        assert sum(r**(j-i)*observable(i,j) for i,j in product(range(n+1),repeat=2))==0
    for L in (3,5,11):
        total=comb(2*s*L,s*L)
        first=sum(comb(n,k)*comb(n*(L-1),s*L-k) for k in range(n+1))
        assert first==total and total*(2*s*L+1)>=2**(2*s*L)
print("12 integer spins: annihilation, traces, 48 overlaps and 36 clock counts passed")

# Midpoint integral of dz/dt cos(t+pi/2).
h=0.001
val=sum(2*tanh(t)*cosh(t)**(-2)*(-sin(t))*h for t in
        ((k+0.5)*h for k in range(-20000,20000)))
assert abs(val+pi/sinh(pi/2))<1e-11
print("homoclinic integral at pi/2: %.9f"%val)

# Samples of the coupled Floquet equation in (x,-y). A numerical diagnostic.
eps,kappa,g=0.01,0.01,0.001
N=5000
dt=2*pi/N
def rhs(t,z,mode):
    x,y=z
    from math import cos
    c=eps*cos(t)
    return (exp(-2*kappa)*(1+c)*y,exp(-2*kappa)*(1-c+g*mode)*x)

def add(z,d,scale):
    return tuple(a+b*scale for a,b in zip(z,d))

def advance(z,mode):
    for j in range(N):
        t=j*dt
        a=rhs(t,z,mode)
        b=rhs(t+dt/2,add(z,a,dt/2),mode)
        c=rhs(t+dt/2,add(z,b,dt/2),mode)
        d=rhs(t+dt,add(z,c,dt),mode)
        z=add(z,(a[i]+2*b[i]+2*c[i]+d[i] for i in (0,1)),dt/6)
    return z

traces=[]
for j in range(8):
    mode=cexp(2j*pi*j/8)
    a,c=advance((1,0),mode)
    b,d=advance((0,1),mode)
    assert abs(a*d-b*c-1)<1e-7
    traces.append(a+d)
assert min(map(abs,traces))>100 and abs(traces[0]-traces[4])>1
print("8 Floquet samples: determinant and mode dependence passed")
