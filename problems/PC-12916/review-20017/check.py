"""Verify shell separation, scale and bridge contractions on exact test cases."""
from fractions import Fraction as F
for a,b,M in [(1,4,48),(1,2,192),(2,3,4092),(3,4,65532)]:
    J=M//12
    assert M%12==0 and (J-1)**b>=M**a
    for r in [1,2,11]:
        last=-10*r
        for i in range(J):
            lo=(M+2+10*i)*r-F(r,2)
            hi=lo+2*r
            assert lo-last>6*r and hi+2*r<2*M*r
            last=hi
    theta=F(1,64)
    assert (2**b)*theta**a<1
    assert (1+2*theta)*theta<1-2*theta
print("Four scale ratios, three subradii and bridge contractions verified.")
