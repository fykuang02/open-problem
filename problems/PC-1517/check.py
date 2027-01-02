from fractions import Fraction as F
# Area fractions for stationary interfaces and two speeds, with independent jumps.
mix=[(F(1,4),F(0)),(F(1,2),F(1)),(F(1,4),F(3))]
S,J=F(4),F(3,10)
def avg(fn): return sum(a*fn(y) for a,y in mix)
def kernel(r,y): return y if r<=y else (r*r+y*y)/(2*r)
def A(r): return J+S*avg(lambda y:kernel(r,y))
def G(z): return avg(lambda y:max(0,z-y*y))
for r in map(F,[1,2,3,5,10]):
    D=A(r)-A(F(0))
    b=avg(lambda y:int(y<=r/2))
    assert 2*D/r<=S<=8*D/(b*r)
    assert 0<=A(r)-S*r/2-J<=S*avg(lambda y:y*y)/(2*r)
    h=F(1,500)
    assert (A(r)-A(r-h))/h<=S*G(r*r)/(2*r*r)<=(A(r+h)-A(r))/h
    print("r, increment, lower/upper S",r,D,2*D/r,8*D/(b*r))
for z in map(F,[0,1,4,9,16]):
    v=(G(z+F(1,10))-G(z))*10
    assert v==avg(lambda y:int(y*y<=z))
    print("squared speed and recovered CDF",z,v)
# At zero probe speed the same A is consistent with all area static.
J2=A(F(0))
assert J2+S/2>A(F(1))
print("zero-speed matched jump model",J2,"moving probe distinguishes it")
