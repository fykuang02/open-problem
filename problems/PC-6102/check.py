"""Exact responses on a small cube, rational projections, and gap examples."""
from fractions import Fraction as F
from itertools import product
import numpy as np
from scipy.integrate import quad

sites = list(product(range(2), repeat=3))
spins = np.array(list(product([-1,1],repeat=8)), dtype=float)
edges = [(i,j) for i,s in enumerate(sites) for j,t in enumerate(sites)
         if i<j and sum(x != y for x,y in zip(s,t)) == 1]
u, v = np.array(edges).T
rng = np.random.default_rng(6102)
count = 0
for J in (rng.choice([-1.,1.], len(u)), rng.normal(size=len(u))):
    # Keep a nonzero selecting field so both terms of G_B are present.
    w = np.exp(.92*(spins[:,u]*spins[:,v])@J + .31*spins.sum(axis=1))
    w /= w.sum()
    mean = w@spins
    for i,j in ((0,7),(0,1),(2,6),(3,5)):
        c = w@(spins[:,i]*spins[:,j])
        m = mean[i]*mean[j]
        g = c*c-4*c*m+3*m*m

        def f(h):
            z = w*np.exp(h*spins[:,j])
            return ((z@spins[:,i])/z.sum())**2

        h = .002
        lhs = (-f(2*h)+16*f(h)-30*f(0)+16*f(-h)-f(-2*h))/(24*h*h)
        assert abs(g-lhs)<2.e-9
        count += 1
print('independent local tilt checks', count)


def a(n):
    return sum((F(1,2*j+1) for j in range(n)), F(0))


def b(n):
    # b_n minus log(2)*a_n. The omitted multiples cancel.
    return sum((sum((F(1,k) for k in range(1,j+1)),F(0))/2/(2*j+1)
                for j in range(n)), F(0))


def R(n,I):
    return (2*n-1)*(I(n)-I(n-1)) - (2*n+1)*(I(n+1)-I(n))


for n in range(1,20):
    assert R(n,a)==0
    assert -R(n,b)==F(1,2*n)
    assert -R(n,lambda j:a(j)**2)==F(4*n,4*n*n-1)
for B,D in ((1,0),(0,1),(2,3)):
    x,y,z = [-R(n,lambda k:B*b(k)+D*a(k)**2) for n in range(1,4)]
    assert 20*y-8*x == B
    assert F(15,4)*(x-2*y) == D
    assert x-16*y+21*z == 0
assert 4*a(2)-3*a(4)==F(32,105)
print('rational differences n=1..19, both coefficient projections and third test passed')


def H(z, n):
    return z**(n-1)*(1-z)*((2*n-1)-(2*n+1)*z)


def test(scale):
    # Direct two-dimensional average on a uniform gap square.
    def average(f):
        return quad(f,0,1/scale,epsabs=1.e-11,epsrel=1.e-11)[0]*scale
    def pair(n):
        return average(lambda x:average(lambda y:H((np.tanh(x)*np.tanh(y))**2,n)))
    j1,j2,j3 = [pair(n) for n in (1,2,3)]
    diag = average(lambda x:H(np.tanh(x)**4, 1))
    slope = average(lambda x:2*(1-scale*x)*H(np.tanh(x)**2,1))
    assert abs(slope/scale**2 - 1)<2.e-7
    assert abs(j1/scale**2 - 4/3)<2.e-7
    assert abs(j2/j1 - .4)<2.e-7
    assert abs(diag/scale - 32/105)<2.e-7
    assert abs((j1-16*j2+21*j3)/j1)<1.e-5
    print('scale',scale,'single slope, independent, coincident, J2/J1',
          *(round(v,7) for v in (slope/scale**2,j1/scale**2,diag/scale,j2/j1)))

for scale in (.0625,.04,.025):
    test(scale)

# Verify the moment recurrence on an arbitrary empirical law of two spins.
atoms = np.array(list(product([-1.,1.],repeat=2)))
w = rng.random((71,len(atoms)))
w /= w.sum(axis=1)[:,None]
c = w@(atoms[:,0]*atoms[:,1])
m = np.prod(w@atoms,axis=1)
for d in range(1,12,2):
    h = np.array([np.mean((c-m)*c**(d-k)*m**k) for k in range(d+1)])
    total = 0.
    for k in range(1,d+1):
        total += np.mean((2*k-1)*c**(d+2-k)*m**(k-1)
                         - 4*k*c**(d+1-k)*m**k
                         + (2*k+1)*c**(d-k)*m**(k+1))
        assert abs(total - (h[0]-(2*k+1)*h[k])) < 1.e-13
print('inverse criterion recurrence on 71 two-spin laws to degree 11 passed')
