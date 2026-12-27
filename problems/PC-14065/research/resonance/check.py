"""Consistency checks for the drift reduction, packet powers and node test."""
from fractions import Fraction as Q
from collections import defaultdict

def cubic(h):
    return 10*h**3-29*h**2+33*h-12

lo=Q(6571,10000)
hi=Q(6572,10000)
for _ in range(100):
    m=(lo+hi)/2
    if cubic(m)<0:
        lo=m
    else:
        hi=m
assert cubic(lo)<0<cubic(hi)
h=(lo+hi)/2
lam=6-8*h
delta=(lam-h)/(h-Q(1,2))
c=5*h-3
b=delta/h
tiny=Q(1,10**28)
assert abs(delta-(5*h-3)*h/(1-h)) < tiny
assert abs(b*(2*h-1)-delta+c) < tiny
assert abs((h-Q(1,2))*delta-lam/2+c)<tiny
assert 0<3*delta-lam<2*h
e=(4-3/h)*delta+(1/h-2)*lam+2*c
assert e<-Q(93,1000)
assert 3*delta-lam-2+2*c<0
print("critical h, lambda, delta, b, c:",*(f"{float(x):.12f}" for x in (h,lam,delta,b,c)))
print("Gaussian exponent relative to forced square:",f"{float(e):.12f}")
for v in (h, Q(6575,10000),Q(6595,10000),Q(665,1000),Q(6666,10000)):
    l=6-8*v
    rho=(5*v-3)*v/(1-v)
    assert rho<v<l
    assert (2*v-1)*rho-Q(2,3)*(1-rho)<0
    assert 3*v-1-3*l/2==15*v-10
    assert 2*v-1-l/2==6*v-4
print("scale and target comparisons passed")

# Each letter is (time,axis), and each key is an ORDERED pair of letters.
# Formal Jordan products avoid any commutativity assumption.
def addcross(out,left,right,coef):
    for i,a in left.items():
        for j,b0 in right.items():
            for x,y,sgn in (('x','y',1),('y','x',-1)):
                X,Y=(i,x),(j,y)
                out[X,Y]+=Q(coef*a*b0*sgn,2)
                out[Y,X]+=Q(coef*a*b0*sgn,2)

for N in (2,4,8,16,32,64,128):
    out=defaultdict(Q)
    for j in range(N):
        addcross(out,{j+1:1},{j:1},1)
    addcross(out,{N:1},{0:1},-1)
    s=1
    while s<N:
        for j in range(0,N,2*s):
            addcross(out,{j+2*s:1,j+s:-1},{j+s:1,j:-1},-1)
        s*=2
    assert not any(out.values())
print("finite-lag angular telescoping through 128 steps: exact")

# Exact identities used for the nonuniform-node test.
r=Q(3,4)
y=Q(3)
assert Q(1,2)-r==-Q(1,4)
assert (Q(1,2)-r)*y*(1-y)==Q(3,2)
for a in (Q(1,2),Q(4,5),Q(9,10)):
    for b0 in (Q(1),Q(5,4),Q(2)):
        rr=a*a
        yy=b0*b0
        dr=2*a*b0-rr*(1+yy)
        assert yy-3+3*dr/rr==6*(r/rr-1)-2*(b0-3/(2*a))**2
print("logarithmic derivative identity and limiting interval curvature passed")
