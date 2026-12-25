"""Rational certificate of the time cut and two wall envelopes."""
from fractions import Fraction as Q
b=Q(135,1000)
A=Q(2508,10000)
r=[Q(1)]*7+[Q(26,100)]+[b]*12
assert sum(r)==1+Q(788,100)
assert sum(x**3 for x in r)<Q(705,100)
assert sum(x**3*(20-j)**2 for j,x in enumerate(r))<Q(454,10)**2
C=Q(188,100)
assert C**5*b/2>(Q(5,4))**2
assert (Q(9,5)*C*Q(454,10))**2*2<218**2
assert (Q(4,5)*A*Q(2,5)*C*74)<12
assert 219**2>218*219+12
def upper(n,Z):
    low=0; high=10**14
    while high-low>1:
        m=(high+low)//2
        if Q(m,10**10)**n>=Z:high=m
        else:low=m
    assert Q(high,10**10)**n>=Z
    return Q(high,10**10)
for t,target in [(11000,Q(287,10000)),(19000,Q(16,1000))]:
    H=Q(219,t)**2
    for z in [b,Q(1)]:
        s=[]
        for i in range(100):
            h=Q(i+1,100)*H; k=(1-Q(i,100))*H
            E=(1+A/t)*upper(5,4*z*(Q(5,2)*h)**3)
            D=A*upper(10,(4*z)**4*(Q(5,2)*h)**2*(2*k/z**3)**5)
            s.append(E+D)
        assert max(s)<target
        print("time",t,"radius",float(z),"force ceiling x 1e8",-(-max(s)*10**8//1))
