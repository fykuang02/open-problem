"""Finite diagnostics only. Exact carry kernel algebra in Q(sqrt 5)."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext

# x+y*phi and phi^2=1+phi
def mul(a,b):
    x,y=a
    u,v=b
    return x*u+y*v,x*v+y*u+y*v

def add(a,b):
    return a[0]+b[0],a[1]+b[1]

C=(F(3,5),F(-1,5))
phi=(0,1)
psi=(1,-1)
pulse={0:C,1:mul(C,phi)}
for j in range(1,90):
    pulse[j+1]=mul(pulse[j],psi)
    pulse[-j]=mul(pulse[1-j],(-1,1))
for k in range(-89,89):
    assert add(pulse[k],pulse[k+1])==add(pulse[k+2],(int(k==0),0))
assert pulse[1]==(F(-1,5),F(2,5))
print("isolated carry kernel, exact recurrence verified")

def sample(precision,m):
    with localcontext() as c:
        c.prec=precision
        g=(1+D(5).sqrt())/2
        lo,hi=D(1),D(2)
        target=D(2).ln()
        for _ in range(precision*4):
            b=(lo+hi)/2
            x,y=(-b).exp(),(-b*g).exp()
            Z=1+x+y
            energy=(x+g*y)/Z
            if Z.ln()+b*energy>target:
                lo=b
            else:
                hi=b
        f0,f1=0,1
        a=[]
        for j in range(m+3):
            a.append(f0*energy)
            f0,f1=f1,f0+f1
        n=list(map(round,a))
        r=[x-y for x,y in zip(a,n)]
        d=[n[i+2]-n[i+1]-n[i] for i in range(m+1)]
        assert all(abs(x)<=1 for x in d)
        assert all(max(map(abs,r[i:i+3]))>=D(1)/3
                   for i,t in enumerate(d) if t)
        return d
m=800
d=sample(215,m)
assert d==sample(250,m)
for j in (100,200,400,800):
    print("first",j,"carry positions, nonzero",sum(map(abs,d[1:j+1])))
print("finite decimal diagnostic, no density inference")
