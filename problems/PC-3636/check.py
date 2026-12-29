"""Exact cusp orders and numerical checks for the real nome parametrization."""
from fractions import Fraction
from math import gcd
from mpmath import mp

w = (2,-3,-2,3)
assert sum(w)==0
assert sum(e*k*k for k,e in enumerate(w,1))==20
assert sum(e*k for k,e in enumerate(w,1))==2
val = [sum(Fraction(e*((k*c)%10-5)**2,200) for k,e in enumerate(w,1))
       for c in range(10)]
assert [v*10/gcd(c,10) for c,v in enumerate(val)] == [0,0,1,0,-1,0,-1,0,1,0]
print("Orders before width:", *val)
# Primitive residues modulo 10 under sign and upper-unitriangular left action
pc = {(a,c) for c in range(10) for a in range(10) if gcd(a,c,10)==1}
orbits = []
while pc:
    a,c = min(pc)
    orb = {((s*a+b*c)%10,s*c%10) for b in range(10) for s in (-1,1)}
    orbits.append((a,c,10//gcd(c,10),val[c]*10//gcd(c,10)))
    pc -= orb
print("Cusps (a,c,width,order):",orbits)
assert sum(r[2] for r in orbits)==36
assert sum(max(-o,0) for a,c,h,o in orbits)==1

mp.dps=80
pi=mp.pi
def f(tau, mode=1):
    q=mp.exp(1j*pi*tau)
    return mp.fprod(mp.jtheta(mode if k%2 else 1,k*pi/10,q)**e
                    for k,e in enumerate(w,1))
def test(t):
    a=1j*mp.mpf(t)
    points=[a,a/(5*a+1),(a+1)/(5*a+6),a+mp.mpf(".5")]
    vals=[f(tau) for tau in points]
    assert max(abs(v.imag) for v in vals)<mp.mpf("1e-38")
    assert abs(vals[1]-f(a,4))<mp.mpf("1e-38")
    assert abs(vals[2]-f(a,3))<mp.mpf("1e-38")
    A,B,C,D=[v.real for v in vals]
    assert 0<D<1/mp.phi<A<1<B<mp.phi**3<C
    print(t,*[mp.nstr(v.real,14) for v in vals])
    return A,B,C,D
print("t A B C D")
for x in ['0.18','0.5','1','2','3']:test(x)
# Product limits through small t via simpler transformed formulas
mp.dps=220
t=mp.mpf('0.02'); v=mp.exp(-pi/(5*t))
A,B,C,D=(f(1j*t),f(1j*t,4),f(1j*t,3),f(1j*t+mp.mpf('.5')))
ratios=[(1-A)/(2*v),(B-1)/(2*v),C*v**2,D/mp.sqrt(v)]
print("small t leading ratios:",*[mp.nstr(v.real,13) for v in ratios])
assert max(abs(x-1) for x in ratios)<mp.mpf("1e-6")
