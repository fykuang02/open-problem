"""Critical p=4 family and exact balances in the argument."""
from fractions import Fraction as F

# In x1 > x2 > 0 and covariance I/2 the angle is pi/4 and p=4.
# For j>=1 add a signed atom size 2^j of TOTAL mass 2^(-4j)/(8j^2)
# to coordinate 1. Means tend to zero toward a face, and the two
# coordinates are independent. At j=0 take centered {-1,0,1} laws.
# The tail fourth moment 1/(8j^2) gives uniform integrability,
# whereas at 4+delta it becomes 2^(j*delta)/(8j^2).
def row(j,axis):
    m=F(0) if not j else F(1,2**(3+(1 if axis==1 else 4)*j))
    L=2**j
    mass=F(1,8*j*j*L**4) if j and axis==1 else F(0)
    unit=F(1,2)+m*m-mass*L**2
    law={1:(unit+m)/2,-1:(unit-m)/2,0:1-unit-mass}
    if mass:
        law.update({L:mass/2,-L:mass/2})
    assert min(law.values())>0 and sum(law.values())==1
    assert sum(x*w for x,w in law.items())==m
    assert sum((x-m)**2*w for x,w in law.items())==F(1,2)
    if mass:
        assert sum(x**4*w for x,w in law.items() if abs(x)>1)==F(1,8*j*j)
    return m

for j in range(81):
    a,b=row(j,1),row(j,2)
    if j:
        assert 0<b<a and b/a==F(1,2**(3*j))
print("fixed covariance and critical tails verified through j=80")
for p in [F(201,100),F(5,2),F(3),F(4),F(17,2)]:
    r=min(p,F(3))
    u=(r-2)/(2*r)
    beta=u/(2*(1+u))
    assert (1-r/2)+u*(r-1)==-u
    end=u*(1-beta)-beta/2
    inside=beta*(F(1,2)-1/r)
    eta=min(end,inside)/2
    lam=min(eta/2,p/2-1)
    assert lam>0
    # For a hypothetical B=2^10 choose R=2^h, without constructing R.
    h=1+int(10/lam)
    assert h*lam>10
    assert p*(1-p/2)/2<=1-p/2
    print("p",p,"lambda",lam,"example log2 R",h)
