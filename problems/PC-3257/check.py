from math import pi, sqrt, gamma
a=sqrt(2)/2
b=1+a
u=5*sqrt(2)/12
v=(1+sqrt(2)/4)/3
c=1/sqrt(2*pi)
def herm(sign):
    f=[c*(a+sign*b), .75+(sign-1)/(2*pi), c*(3*(u+sign*v)-(a+sign*b))/sqrt(2), c*(2*(a+sign*b)-3*(u+sign*v))/sqrt(2)]
    return f,1.5+sign/pi-sum(x*x for x in f)
f,F=herm(-1)
g,G=herm(1)
p,q,r,t=[x*y for x,y in zip(f,g)]
r+=t
B=sqrt(F*G)
assert -.385<p<-.384 and .323<q<.324 and -.249<r<-.248 and B<.111
print('projection, residual, upper',p,q,r,B,(p-q*q/(4*r)+B)/2)
# Tail moments of dot product of two uniform directions.
# Integrate using z = cos(theta) on 0 ... pi/3.
from math import cos,sin
for d in [3,4,5,6,7,8,9,11,15,20,30,50]:
    c0=gamma(d/2)/(sqrt(pi)*gamma((d-1)/2))
    def average(n):
        out=[0.0,0.0,0.0]
        for k in range(n+1):
            theta=k*pi/(3*n)
            x=cos(theta)
            w=1 if k==0 or k==n else 4 if k%2 else 2
            y=c0*pi/(9*n)*w*sin(theta)**(d-2)
            for j in range(3):
                out[j]+=y*x**j
        return out
    m=average(2000)
    assert max(abs(s-t) for s,t in zip(m,average(1000)))<1e-10
    base=-(p*m[0]+q*m[1]+r*m[2])/4
    print(d,'cap mass %.8g normalized deficit gain [%.8g, %.8g]'%(m[0],base-B*m[0]/4,base+B*m[0]/4))
