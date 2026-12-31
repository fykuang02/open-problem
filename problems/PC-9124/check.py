from fractions import Fraction as F
lo,hi=F(333,1000),F(334,1000)
assert 14+F(1,10)<128*lo**2<128*hi**2<15-F(1,10)
for n in range(1,10000,2):
    assert 16*((n+4)**2-2*(n+2)**2+n**2)==128
for j in range(6):
    q=[(k-2,k+3) for k in range(6+j,10000,6)]
    assert all(x[1]<y[0] for x,y in zip(q,q[1:]))
print("odd second differences, uniform radius separation and 6 bin classes verified")
