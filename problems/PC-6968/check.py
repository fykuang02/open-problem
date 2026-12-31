from itertools import product
from math import exp, isclose
# Check a noncommuting three-site open path XX+ZZ by counting its known
# rotated XX+YY one-particle energies on each occupied path.
from math import cos,pi
def weight(size):
    return prod((1+exp(-4*beta*cos(pi*j/(size+1))))/(2*g)
                for j in range(1,size+1))
def prod(xs):
    r=1
    for x in xs:
        r*=x
    return r
beta=0.4
g=3 # stress the combinatorial identity independently of the sufficient bound
Z=[1.]
for n in range(1,11):
    direct=sum(prod(weight(len(c)) for c in ''.join(bits).split('0') if c)
               for bits in product('01',repeat=n))
    rec=Z[-1]+sum(weight(s)*Z[max(0,n-s-1)] for s in range(1,n+1))
    assert isclose(direct,rec,rel_tol=1e-12)
    Z.append(rec)
print("path flag enumeration and deletion agree through length 10")
for D in range(1,9):
    B,K=(2*D)**2,2**(2*D+1)
    a=1/(4*B*K)
    assert a*K/(1-B*a*K) <= 1/3
print("deletion slack checked for D=1,...,8")
