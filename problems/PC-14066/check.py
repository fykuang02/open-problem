"""Normalized current on a periodic ring, tested by commutator series."""
from fractions import Fraction as Q
from math import sqrt
L = 5
n = 1 << L
def zero():
    return [[0j]*n for _ in range(n)]
def add(A, B, f=1):
    return [[x + f*y for x,y in zip(a,b)] for a,b in zip(A,B)]
def comm(H, A):
    out = zero()
    for i,row in enumerate(H):
        for j,h in enumerate(row):
            if h:
                for k in range(n):
                    out[i][k] += 1j*h*A[j][k]
                    out[k][j] -= 1j*h*A[k][i]
    return out
def dot(A,B):
    return sum(x.conjugate()*y for a,b in zip(A,B) for x,y in zip(a,b))/n
def avg(H, T):
    C = A = X
    for k in range(1, 35):
        C = add(zero(),comm(H,C),T/(k+1))
        A = add(A,C)
    return A
H,V,X = zero(),zero(),zero()
for b in range(n):
    for j in range(L):
        k=(j+1)%L
        a,d=(b>>j)&1, (b>>k)&1
        V[b][b] += (a-.5)*(d-.5)
        if a!=d:
            c=b^(1<<j)^(1<<k)
            H[c][b] += 0.5
            X[c][b] += 0.5j*(d-a)/sqrt(L)
assert abs(dot(X,X)-.125)<1e-14
H=add(H,V,.71)
A=avg(H,.81)
assert abs(dot(A,comm(V,A)))<1e-14
assert dot(comm(V,A),comm(V,A)).real>1e-3
# Independently compare the first Duhamel variation with a central difference.
C,dc,da=X,zero(),zero()
for k in range(1,35):
    dc=add(zero(),add(comm(V,C),comm(H,dc)),.81/(k+1))
    C=add(zero(),comm(H,C),.81/(k+1))
    da=add(da,dc)
h=1e-5
diff=add(avg(add(H,V,h),.81),avg(add(H,V,-h),.81),-1)
err=add(da,diff,-.5/h)
assert dot(err,err).real < 1e-20
for nu in range(3,41):
    a=Q(2*(nu-1),3)
    assert -nu + Q(3,2)*a==-1
    assert (2/a<Q(1,2)) == (nu>7)
print("L=5, mass 1/8, nonzero commutator, zero self-pairing")
print("Duhamel variation agrees to 1e-10 in trace norm L2")
print("Power balance and threshold verified for nu = 3,...,40")
