from math import exp, pi, sin, sqrt
from cmath import exp as phase
def value(N,m,n,occupied):
    if not n:
        return abs(sum(phase(2j*pi*m*i/N) for i in occupied))**2
    return sum((j+n)%N not in occupied for j in occupied)
for N in (64,128,256):
    even=set(range(0,N,2))
    block=set(range(N//2))
    h=sqrt(2*pi/N)
    count=0
    for m in range(-N//2,N//2):
        for n in range(-N//2,N//2):
            if not 1<=h*h*(m*m+n*n)<=2:
                continue
            d=value(N,m,n,even)-value(N,m,n,block)
            pred=N//2*(n%2)-abs(n) if n else -(sin(pi*m/2)/sin(pi*m/N))**2
            assert abs(d-pred)<1e-8
            count+=1
    x=round(1/h)*h
    # q=(x,0). w=-i sin(a cross b/2) exp(-|a|^2-|b|^2-|c|^2)
    k=sum(sin(x*h*j/2)**2*exp(-x*x-(i*h)**2-(x+i*h)**2-2*(h*j)**2)
          for i in range(-60,61) for j in range(-60,61))/(2*pi*N)
    exact=exp(-1.5*x*x)*(1-exp(-x*x/8))/(16*pi)
    assert abs(k-exact)<1e-11
    print("N",N,"Slater modes",count,"contracted coefficient",round(k,10))
