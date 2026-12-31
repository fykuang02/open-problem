from fractions import Fraction as F
from math import exp, pi

w1=[F(i,12) for i in (-77,214,-234,122,-25)]
w2=[F(i,24) for i in (71,-236,294,-164,35)]
for p,w in enumerate((w1,w2),1):
    for k in range(5):
        assert sum(z*j**k for j,z in enumerate(w,1))==int(k==p)
assert sum(map(abs,w2))==F(100,3)
assert F(4,3)-F(1,3)*2**2==0
# Dimensionless synthetic responses, arbitrary intercepts and fifth derivative.
for v in [F(3,5), F(7,20)]:
    a,b,z=F(2),F(-1,3),F(1,5)
    for c in (1,F(3,2),2):
        mixed=[5-b/v*j-z/v**2*j*j for j in range(1,6)] # 2 pi M
        energy=[2+(c+12*(b*b-2*a*z)/v**2)*j*j-72*z*z/v**4*j**4
                for j in range(1,6)] # 24 pi M
        dot=lambda w,y:sum(a*b for a,b in zip(w,y))
        B,Z=-dot(w1,mixed),-dot(w2,mixed)
        assert dot(w2,energy)-12*(B*B-2*a*Z)==c
for xi in (1.4,2.):
    print('decay length',xi,'first width',next(w for w in range(2,50) if 40*exp(-(w-1)/xi)<0.05))
print('single-sample absolute error bound for a 0.1 allowance: %.7g' % (0.1/(800*pi*100**2)))
