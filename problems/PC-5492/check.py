"""Exact overlapping-mask recursion, including the independent-tick factor."""
from fractions import Fraction as F
from collections import defaultdict

a={0:F(1)}
for n in range(8):
    M=2**n
    assert all(a.get(x,0)==max(0,1-F(abs(x),M)) for x in range(-M,M+1))
    def c(j):
        return sum(v*a.get(x-j*M,0) for x,v in a.items())/M
    assert c(0)==F(2,3)+F(1,3*M*M)
    assert c(1)==F(M*M-1,6*M*M)
    assert c(2)==0 and c(0)+2*c(1)==1
    # M independent fine ticks cancel one power of the M^-3 covariance factor
    print("depth",n,"variance",c(0)**2,"axial",c(0)*c(1),"diagonal",c(1)**2)
    b=defaultdict(F)
    for x,v in a.items():
        for j,w in [(-1,F(1,2)),(0,1),(1,F(1,2))]:
            b[2*x+j]+=v*w
    a=b
def kernel(x):
    return {0:F(2,3),1:F(1,6),-1:F(1,6)}.get(x,0)
for j in range(-3,4):
    assert sum(kernel(2*j+x-y)*F(2-abs(x),2)*F(2-abs(y),2)
               for x in range(-1,2) for y in range(-1,2))/2==kernel(j)
print("Gaussian covariance fixed, integrated covariance 1")
