"""Check the wrapped signs, residual size and Fourier factors."""
from math import pi,sin,cos,sqrt,factorial
def model(n,j,t):
    k=2*pi*(j+.5)/n
    q=pi*j*j/n
    w=2*sin(k/2)
    z=(.5-2*t)*sin(k/2)
    p=sqrt(2)*cos(q)*cos(z)
    r=sqrt(2)*sin(q+k/2)*sin(z)
    dp=sqrt(2)*cos(q)*sin(z)*w
    dr=-sqrt(2)*sin(q+k/2)*cos(z)*w
    return p,r,dp,dr
for n in (64,128,256,512):
    t=.7
    a=[model(n,j,t) for j in range(n)]
    err=max(max(abs(dp-r+a[j-1][1]),abs(dr-a[(j+1)%n][0]+p))
            for j,(p,r,dp,dr) in enumerate(a))
    assert err<40*(1+t)/n
    assert max(abs(x-y) for x,y in zip(a[0],model(n,n,t)))<1e-10
    print(n,'maximum residual',round(err,7))
for m in (1,2,3):
    x=1.0
    v=sum((-1)**l*(x/2)**(2*m+2*l)/(factorial(l)*factorial(2*m+l)) for l in range(24))
    z=sum(cos(2*pi*m*i/1024)*cos(x*sin(pi*i/1024)) for i in range(1024))/1024
    assert v>0 and abs(v-z)<1e-12
    print(m,'initial normalized lag',round(v/2,10))
