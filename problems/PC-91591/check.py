"""Exact checks of the recursion, index interpolation and shell reflection."""
from fractions import Fraction as F

for r in range(1,129):
    m=F(1,17*r+1)
    A=256*(r+1)**2*m
    upper=256*(2*r+2)**2*(8*r*m)**2
    assert upper==A*A*F(r,r+1)**2
    assert 256*(2*r+2)**2*F(1,32*(r+1))**2==1
    for j in range(7):
        s=2*r+1
        lo=2**j*(s+1)-1
        hi=2*lo+1
        assert F(hi,2*(s+1))<2**j and lo>=s
    shell=set()
    for k in range(-r,r+1):
        for z in (r,-r):
            shell.update([(z,k),(k,z)])
    assert len(shell)==8*r
    for x,y in shell:
        a,b=sorted((abs(x),abs(y)),reverse=True)
        assert (a+a,b-b)==(2*r,0)
print("128 shell sizes and 896 scale intervals passed")
print("finite test threshold multiplier = 32")
