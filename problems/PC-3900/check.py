"""Two-radius calibration by midpoint integration, xi as unit of distance."""
from math import pi, sqrt, acos, fsum
def geom(u,n):
    a,b=abs(1-u),1+u
    out=[a*a*min(1.,u**-2)**m for m in (1,2,3,4)]
    d=(b-a)/n
    for i in range(n):
        r=a+(i+.5)*d
        w=(acos((r*r+1-u*u)/(2*r))+u*u*acos((r*r+u*u-1)/(2*r*u))
            -.5*sqrt((b*b-r*r)*(r*r-a*a)))/(pi*u*u)
        for j in range(4):
            out[j]+=2*d*r*w**(j+1)
    assert abs(out[0]-1)<5/n**2
    _,x,y,z=out
    assert x*z>y*y
    return y/x**1.5,z/x**2,x
def noise(a):
    n=2048
    t=n+a
    x,y,z=[fsum((a+j)**-m for j in range(n))+t**(1-m)/(m-1)+
           .5*t**-m+m*t**(-m-1)/12 for m in (2,3,4)]
    return 2*y/x**1.5,6*z/x**2
def root(f,l,h):
    assert f(l)*f(h)<0
    down=f(l)>0
    for i in range(32):
        m=(l+h)/2
        if (f(m)>0)==down:l=m
        else:h=m
    return m
def solve(n):
    u=root(lambda x:geom(2*x,n)[0]/geom(x,n)[0]-.74/1.14,.1,3.)
    g=geom(u,n)[0]
    a=root(lambda x:noise(x)[0]*g-1.14,.05,2)
    print("n, xi, alpha",n,2/u,a)
    s,k=noise(a)
    results=[]
    for r in (2,4,8,16):
        d,e,v=geom(r*u/2,n)
        results.extend([s*d,k*e,pi*(2/u)**2/v])
        print(r,*["%.7g"%x for x in results[-3:]])
    return results
if __name__=="__main__":
    first=solve(1024)
    second=solve(4096)
    assert max(abs(x/y-1) for x,y in zip(first,second))<2e-5
