from fractions import Fraction as F
from math import isqrt, factorial
def atan(n,m):
    return sum(F((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(m))
lo=16*atan(5,14)-4*atan(239,7)
hi=16*atan(5,15)-4*atan(239,6)
assert lo<hi<F(3141593,10**6)
D=10**12
def cos_bounds(j,N):
    x=lo*j/N
    v=sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(15))
    err=(hi-lo)+F(22,7)**30/factorial(30)
    return ((v-err)*D//1, -(-(v+err)*D//1))
N=400
z=[cos_bounds(j,N) for j in range(N+1)]
assert (F(173205,200000)+F(2,3))/hi>F(48787,100000)
assert F(173205,10**5)**2<3
for a,b,cap,g in ((-90,34,400,35),(-100,80,404,48),(-120,150,419,62)):
    u=v=0
    for i,(xl,xh) in enumerate(z):
        for j,(yl,yh) in enumerate(z):
            k=max(abs(xh-yl),abs(yh-xl))
            m=max(abs(a*D+2*b*(xl+yl)),abs(a*D+2*b*(xh+yh)))
            w=max(D//20,isqrt((1000*k)**2+m*m)//1000+1)
            u+=w*(1 if i in (0,N) else 2)*(1 if j in (0,N) else 2)
            if max(i,j)<N:
                l=z[i+1][0]
                r=z[j+1][0]
                k=max(l-yh,r-xh,0)
                m=max(0,a*D+2*b*(l+r),-a*D-2*b*(xh+yh))
                w=max(D//20,isqrt((1000*k)**2+m*m)//1000)
                v+=D*D//w+1
    W=F(u,4*D*N*N)+hi**2*F(1000+2*b,4000*N*N)
    assert W/2+F(a,12000)-F(48787*b,200000000)<F(cap,1000)
    assert F(D*N*N,v)>F(g,100)
    print('1000A, 1000B:',a,b,'cap below',F(cap,1000),'stripe coefficient above',F(g,100))
