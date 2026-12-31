"""Exact rational checks for the modified geodesic estimates, dimension 24."""
from fractions import Fraction as F
from math import comb

M,d,n,g=48,24,52000,2080
def prob(b):
    # Interleave walks in successive coordinates. Target has 2b entries equal to 1.
    prev=[1]+[0]*90
    for i in range(d):
        s=int(i<2*b)
        prev=[sum(prev[k-j]*comb(k,j)*comb(j,j//2) for j in range(s,k+1,2))
              for k in range(91)]
    return [F(prev[2*i],M**(2*i)) for i in range(46)]
P=[prob(b) for b in range(3)]
tail=F(466,1000)**24*F(12,46)**12*(1+F(8*46**2,g**2))*(1+F(46,9))
assert M*(sum(P[0][1:])+2*tail)<F('1.069')
assert 570*(sum(P[0][j]+360*P[1][j]+n//2*P[2][j] for j in range(11,46))+n*tail)<F('.005')
a=F(17,27)
x=20*a/19
assert F('2.7')*F('1.7')*(x-a)/x**20<570
assert 1/(F('.7')-a)+F(1,1)/F('1.7')<F(20,1)
# For s>=.7, s/(s-a)+s/(1+s) <= .7/(.7-a)+1.
assert F('.7')/(F('.7')-a)+1<20

def logui(x):
    assert x>=1
    h=0
    while x>2:
        x/=2
        h+=1
    def core(z):
        w=(z-1)/(z+1)
        y=2*sum(w**i/i for i in range(1,24,2))
        return y,y+2*w**25/(25*(1-w**2))
    u,v=core(x)
    U,V=core(F(2))
    return u+h*U,v+h*V

assert (d*logui(4*F('2.72')*(2*F('1.12')*n/d+1))[1]+3)/n<F('.0051')
l,L=logui(F(2))
assert 3*F('1.069')**2/(F('.034')*(8*l)**2)<F('3.30')
assert 4*L+F('3.30')/M<F('2.8414')
print('Verified d=24 walk, entropy and coupling estimates')
for q,B,s in [(3,F('2.8414'),F('.952')),(4,F('3.46'),F('.803')),(5,F('3.88'),F('.729'))]:
    a=F(q-1,q)
    if q>3:
        assert 2*(q-1)*logui(F(q-1))[1]/(q-2)/(1-F((q-1)**2,2*(q-2)**2)*F('.023'))<B
    beta=B/M
    T=1+beta/(2*(1-beta/3))
    assert F(2,3)*(T+T*T*beta/M)<F('.8')
    c,rho=(F('.512'),F(1)) if q==3 else (F('.56'),F('.82'))
    assert 1/(2*(1-beta/3))*(1-F('1.9998')/M)+T*T/M<c
    if q==3:
        assert T<F('1.031') and T*B<3
    else:
        assert 1/T**2>rho
    D=1+B/q
    assert B>D
    lam=B/(q-1)+rho*D/(a*B)
    assert F('2.7')*s*s<lam
    Z=-1+(a-F('.5'))*B+B*B/(8*M)
    Z=max(Z,F('-.50')) if q==3 else max(Z,F(0))
    rate=(-F('.9999')*logui(q/B)[0]+F('.0051')+F('.001')*a*B
          +(Z+c*B*B/q+D/2)/M+a*B/2*(F('.005')+(1-s)**2))
    print('q',q,'rate upper',float(rate))
    assert rate<F('-.001')
