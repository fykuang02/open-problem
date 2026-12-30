"""Exact rational angular upper bound for the eleven-layer block."""
from fractions import Fraction as F
from math import comb
M=10**15
def up(x):
    return -(-x.numerator*M//x.denominator)
def bound(i,j):
    a,b=sorted((abs(i),abs(j)))
    if a==0:return up(F('0.19')**b/2) if b else M
    if i*j<0:return up(F(1,8)*F(1,5)**(a+b))
    return up(min(F('0.30') if a==1 and i!=j else F(1),2*F(5,2)**a*F(4,7)**b))
# Due to symmetry replace all modes by their negatives simultaneously if needed.
J=range(-72,73)
B={(i,j):bound(i,j) for i in J for j in J}
def compute():
    value=0
    for a in range(-14,15):
     for b in range(-36,37):
      t=B[0,a]*B[a,b]
      for c in range(-36,37):
       u=t*B[b,a+c]*B[-a+c,-b]*B[-b,-a-c]
       for d in range(-14,15):
        if (a==b and c==d and abs(a)+abs(c)<=1):continue
        value+=u*B[a+c,d]*B[d,-a+c]*B[-a-c,-b-d]*B[-b-d,-c]*B[-c,-d]*B[-d,0]
    return F(value,M**11)
x=F('0.19')
y=F(4,7)
A=(7+x*(6/(1-x)**2+7/(1-x)))
tail=x**15*(97/(1-x)+6*x/(1-x)**2)+4*(1+F('0.475'))/(1-F('0.475'))*y**37/(1-y)
error=compute()
print('finite absolute remainder, analytic tail',float(error),float(2*A*tail))
assert error+2*A*tail<F('0.000030')
for row in [('0.17157287525','0.172','0.08544','0.96255','0.992544179'),('0.172','0.19','0.085','0.954','0.99252')]:
    l,u,a,m,q=map(F,row)
    assert (3-F('0.17157287525'))**2>8
    X=l*l
    sq=(1-X)*(sum(F(comb(2*j,j),4**j)**2*X**j for j in range(20))+X**20/(1-X))**2
    assert sq<q*q
    assert (1-u*u)*(l*(F(1,2)+3*l*l/16))**2>a*a
    assert (1-u*u)*(1-3*u*u/(4*(1-u*u)))**2>m*m
    assert 1-m*m<F('0.3')**2
    total=q**11-4*F('.99')**2*a**4*m**5+F('.000030')
    print('angular bound',float(total))
    assert total<F('0.920834')
lam=F('1.085971')
assert lam*F('0.9208345')<1
s=(lam-1)/(lam+1)
assert 11/(2*(s+s**3/3+s**5/5))<F('133.375')
print('A_* < 133.375')
