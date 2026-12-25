"""Reproduce coefficients by local Wick contractions and test the Fresnel limit."""
from functools import lru_cache
import math
import sympy as sp
from scipy.special import fresnel

g = sp.Symbol('g', real=True)
half = sp.Rational(1, 2)

def nn(a):
    x,y = a
    return {(x+1,y),(x-1,y),(x,y+1),(x,y-1)}

def pair(a,b):
    (p,i),(q,j) = a,b
    if p == q:
        return 0
    if i == j:
        return half
    if j in nn(i):
        return g if p else -g
    assert (sum(i)-sum(j)) % 2 == 0
    return 0

@lru_cache(None)
def wick(ops):
    if not ops:
        return sp.S.One
    return sum((-1)**(j-1) * pair(ops[0],ops[j]) * wick(ops[1:j]+ops[j+1:])
               for j in range(1,len(ops)))

def hop(i,j,spin,sign):
    # One spin hops from j to i. The opposite spin has n_a (1-n_b).
    a,b = (i,j) if sign == 1 else (j,i)
    factor = ((True,i),(False,j))
    proj = ((True,a),(False,a),(False,b),(True,b))
    return (factor,proj) if spin == 0 else (proj,factor)

def expectation(x,y=((),())):
    return wick(x[0]+y[0])*wick(x[1]+y[1])

i,j = (0,0),(1,0)
plus = hop(i,j,0,1)
edges = sorted({edge for p in (i,j) for q in nn(p) for edge in ((p,q),(q,p))})
assert len(edges)==14
C=0
for a,b in edges:
    for spin in (0,1):
        minus = hop(a,b,spin,-1)
        C += 8 * (expectation(minus,plus)-expectation(plus,minus))
C = sp.factor(C)
assert C == 0
A = sp.factor(-8*expectation(plus))
K = sp.factor(-8*g-2*A)
assert sp.simplify(A+8*g*(half**2+g**2))==0
print('A =',A)
print('K0 =',K)
print('C =',C)
print('overlapping directed bonds incl. two spins:',2*len(edges))
tau = sp.Rational(5,4)
for name,x in (('A',A),('K0',K),('C',C),('sqrt coefficient',A*sp.sqrt(sp.pi*tau)),
               ('constant in energy',K+sp.pi*tau*C/2),
               ('constant in U*plateau',sp.pi*tau*C/2),
               ('scaled gap',-K)):
    print(name,sp.N(x.subs(g,2/sp.pi**2),13))
print('Floquet time exponent',format(math.log(2)/(64*math.pi*8),'.12f'))
for u in (40,400,4000,40000):
    lam=u/float(tau)
    s,c=fresnel(float(tau)*math.sqrt(lam/math.pi))
    F=math.sqrt(math.pi/lam)*((0.5-c)+1j*(0.5-s))
    endpoint=1j*complex(math.cos(u*float(tau)/2),math.sin(u*float(tau)/2))/u
    ratio=abs(F-endpoint)*lam**2*float(tau)**3
    print('U',u,'Fresnel endpoint scaled residual',format(ratio,'.5f'))
    assert ratio < 2
