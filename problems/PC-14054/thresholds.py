"""Compare the sequential and simultaneous triplet-purity bounds by integer arithmetic."""
from math import isqrt
from fractions import Fraction as F
R=10**9
def G(a):
    assert F(1,4)<a<=1
    b=3*(4*a-1)
    x=(1+F(isqrt(b.numerator*R**2//b.denominator),R))/4
    # lower bound by downward rounding x in explicit extremal expression
    exact=(x**4+(1-x)**4/27)/a**2
    return F(int(R*exact),R)
# When p = P_s(n,t), q = P_tau(2n,t), the rotated pair is S = P_s(n,2t), T = q.
for num in (737,740):
    p=q=F(num,1000)
    print("successive updates",num,"/1000")
    assert (p*p*q)**2<F(1,4)  # even with G(q) replaced by 1
    for i in range(5):
        p=G(p*p*q)
        q=G(q*q*p)
        print(i+1,int(R*p),int(R*q))
    assert min(p,q)>=F(99,100)
for num in (605,610):
    z=F(num,1000)
    print("simultaneous updates",num,"/1000")
    for i in range(5):
        p=G(z)
        z=G(z*z*p)
        print(i+1,int(R*p),int(R*z))
    assert min(p,z)>=F(99,100)
