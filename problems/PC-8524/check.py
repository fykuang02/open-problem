"""Integer outward bounds. Quantities outside the inner loops use rational arithmetic."""
from fractions import Fraction as F
from math import isqrt
S=10**18
Q=2**30
def ceil(n,d): return (n+d-1)//d
def down(x): return x.numerator*S//x.denominator
def up(x): return ceil(x.numerator*S,x.denominator)
def rootup(x): return isqrt(x.numerator*S*S//x.denominator)+1
def elo(x):
    assert 0<=x<Q
    y=down(1-x/Q)
    for _ in range(30): y=y*y//S
    return y
def ehi(x):
    assert 0<=x
    y=up(1/(1+x/Q))
    for _ in range(30): y=ceil(y*y,S)
    return y
D=340
J=640
T=1000
pi=F(314159,100000)
b=F(1,190)
a=F(965,100000)
l=F(9877,10000)
h=F(10123,10000)
eps=F(1,10**6)
assert (a-2*eps)**2>(b/2)**2+(1+b/2)*(F(22,7)/D)**2
assert l<=1-b/2-a and h>=1+b/2+a and (2*h+b)*190<386
u=F(1,2)-a-2*eps
lam=120
mu=F(2272,100000)
z=0
for k in range(D):
    x=pi*min(k,D-k)/D
    w=max(F(0),x-x**3/6-2*a/l)
    z+=ehi(lam*w*w/2)
prev=F(0)
tally=0
for i in range(1,T+1):
    eta=F(i*135,1000*T)
    B=rootup(((1+eta)**2-1)*h*h/4)
    pad=up((1+eta)*a+b+2*eps)
    shift=pad+up(2*F(B,S)*a/l)
    m=0
    for j in range(J):
        # floor u_j and divide downward by 1+eta
        v=max(0,2*(u.numerator*j*S//(u.denominator*J)-shift))
        v=v*eta.denominator//(eta.denominator+eta.numerator)
        height=pad+ceil(B*(1+isqrt(S*S-v*v)),S)
        m+=S*S//height
    modulus=u*m/(J*S)
    prob=S if modulus<F(5,2) else min(S,ceil(1427*ehi(pi*modulus/3),1000)+1000)
    tally+=(ehi(lam*prev)-elo(lam*eta))*prob
    prev=eta
tally+=ehi(lam*prev)*S
rho=F(tally*z,S*S*elo(lam*mu))
print("Upper bounds (millionths): row sum, BK sum, contraction")
print(ceil(z*10**6,S),ceil(tally*10**6,S*S),up(rho)//10**12+1)
assert rho<1
target=F(365,100000)
assert 386*ehi(F(6))<S
assert elo(target*6)*(1+mu*l/h)>S
print("Exponent strictly above 1.00365")
