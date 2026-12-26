from fractions import Fraction as F
# Gaussian covariance and strict controllability for one OU coordinate.
from math import exp
for h in (0.05,0.1,0.25,0.5,1):
    a=exp(-h)
    xx=2*h-4*(1-a)+1-a*a
    vv=1-a*a
    xv=(1-a)**2
    assert xx*vv>xv*xv
    print("h, determinant",h,format(xx*vv-xv*xv,'.9g'))
# Exact cancellation of the projected forces in a two-state fibre.
# Interpreting weight derivatives as a local jet avoids spatial differencing.
for alpha in (F(1,8),F(1),F(9)):
    for beta in (F(1),F(3,2)):
        for w1 in range(1,6):
            for w2 in range(1,6):
                for g1,g2 in [(1,-2),(5,3)]:
                    gradA=F(w1*g1+w2*g2,w1+w2)
                    gradlog=-beta*gradA/(1+alpha)
                    for g in (g1,g2):
                        gradlogjoint=-beta*g+beta*alpha*gradA/(1+alpha)
                        assert gradlogjoint+beta*g+alpha*gradlog==0
                    assert (1+alpha)*gradlog+beta*gradA==0
print("300 fibre identities checked")
