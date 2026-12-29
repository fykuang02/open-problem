"""Finite geometry and analytic constants. No transfer-certificate rerun."""
from fractions import Fraction as F
from itertools import product


def box(h,x=0,y=0):
    return set(product(range(x-h,x+h+1),range(y-h,y+h+1)))


def orbit(p,s):
    return (p[0]-2*s*p[1])%5


moves = [(i,j) for i,j in box(3) if 0<max(abs(i),abs(j)) and min(abs(i),abs(j))<=2]
for h in (2,4,5):
    overlaps = [box(h)&box(h,*p) for p in moves]
    assert min(map(len,overlaps))==(2*h-2)*(2*h-1)
    print("radius",h,"minimum overlap",min(map(len,overlaps)))
    if h==2:
        for s in (-1,1):
            for overlap in overlaps:
                for r in range(5):
                    n = sum(orbit(v,s)==r for v in overlap)
                    assert n>=1 and len(overlap)-n>=4
# An outer support vertex 0 lies in a square whose center is in box(1).
# It cannot be the midpoint of two opposite interior neighbors.
for d in box(1):
    for a,b in [((-1,0),(1,0)),((0,-1),(0,1))]:
        assert {a,b} & box(1,*d)

beta=F(9,10**5)
z0=F(207,512)
k=F(25)-F(4,5)*5
A4=F(81)-F(4,5)*42
A5=F(121)-F(4,5)*72
assert k==21 and max(5*A4/4,A5)<64
C=k*2+64+F(24,5)
u0=(z0*(1-C*beta))**5
assert u0>F(1027,10**5)
print("incompatibility coefficient",k,"interior bound",A5,"total",C)
print("certified cutoff from input estimates %.10f"%float(u0))
print("mismatch bound", F(34+4*(2+96+47)+2*(160+484),10**5))
