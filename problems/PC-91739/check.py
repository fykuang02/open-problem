"""Deterministic algebra checks for the three sphere designs."""
from fractions import Fraction as Q
from itertools import product
# A radial convolution potential b+c*r^2+d*r^4 has Laplacian 6c+20d*r^2.
c,d = Q(1,12),-Q(1,120)
assert 6*c==Q(1,2) and 20*d==-Q(1,6)
L0,Lr,Lz=Q(1,2)-2*c,-Q(1,6)-4*d,-8*d
assert L0+Lr*Q(3,5)+Lz*Q(1,5)==Q(4,15)
v0=L0-Q(4,15)
assert v0+Lr+Lz==0 and 2*Lr+4*Lz==0
assert (-Q(1,3))*(-3)==1
print("static correction",v0,Lr,Lz)
for z in [Q(j,50) for j in range(501)]+[Q(10**j) for j in range(1,8)]:
    assert 2*(1-z*z+z**4)>=1+z**4
    ratio=(1+z*z)**2/((1+z**3)*(1+z))
    assert Q(1,2)<=ratio<=2
for x,D in product([10.**-j for j in range(1,11)],[10.**j for j in range(1,11)]):
    kc=1.5*x
    delta=D**-3+x**3
    F=kc**2/(1/3-4*kc**2/15)
    gamma=F*delta/kc
    for sign in (-1,0,1):
        k=x*(1.5+sign*delta/4)
        a=(-k*k-1j*gamma*k)/F
        assert .99<-a.imag/delta<1.01
        assert abs(a+1/3-4*k*k/15)<2*delta+1.e-14
# Check that a sparse family of axial tests fits in both caps.
for j in (2,3,4,5,6):
    s=10.**(-j)
    radius2=2*(s**.5/8+s/40)**2+(1-s+s/40)**2
    assert radius2<1
    assert 3*(3-1/20)**2/((3-1/20)**2+2*(1/20)**2)-1>1.99
print("transverse kernel, crossover, band and cap estimates passed")
