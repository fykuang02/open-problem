# Outward rounding by integer arithmetic. Values in tables have denominator Q.
from fractions import Fraction as F
N=4096
Q=10**12
def up(a,b):
    return (a+b-1)//b
def apply(f):
    out=[]
    for i in range(N):
        t=up(N**3*(N+i+1)*maxf,2*100**2*N**4)
        for a in range(1,101):
            d=a*N+i
            lo=N*N//(d+1)
            hi=min(N-1,N*N//d)
            assert hi-lo<=1
            t+=up(N*N*(N+i+1)*max(f[lo],f[hi]),d*d*(d+N))
        out.append(t)
    return out
f=[Q+sum(up(Q*(N+i+1),(N<<j)+i+1) for j in range(1,32))
   +up(2*Q,2**31) for i in range(N)]
w=lambda i:F(20*N+3*i,20*(N+i))
for r in range(5):
    maxf=max(f)
    f=apply(f)
v=max(F(f[i],Q)/w(i+1) for i in range(N))
print("Ceiling of T^5 P f / w in millionths",up(v.numerator*10**6,v.denominator))
assert 4*F(22,7)*v/(1-F(405,1000))<F(71,100)
def lowerlog(a,b):
    assert a>=b
    t=Q*(a-b)//(a+b)
    p=t
    total=0
    for j in range(120):
        total+=2*p//(2*j+1)
        p=p*t*t//Q**2
    return total
g=0
for i in range(1,N+1):
    x=F(i,N)
    m=1+F(71,100)*x*w(i)
    r=F(211,100)*x
    lo=0
    hi=2**24
    D=hi
    a=m.numerator*r.denominator
    b=r.numerator*m.denominator
    while hi>lo+1:
        z=(hi+lo)//2
        if 9*a*z**3+10*b*z*z*D-2*a*z*D**2-b*D**3>=0:
            hi=z
        else:
            lo=z
    y=F(165,169)**2*(1+F(lo,D)**2)**11/(m*F(hi,D)**2+r*F(hi,D))**2
    g+=lowerlog(y.numerator,y.denominator)*N//(N+i)
# log(2) < 693148/10^6 by summing atanh series with a geometric tail.
assert 2*sum(F(1,3**j*j) for j in range(1,22,2))+F(3,3**23)<F(693148,10**6)
G=F(g,2*N*Q)/F(693148,10**6)
print("Certified average above",G.numerator*10**6//G.denominator,"millionths")
assert G>F(147,100)
assert F(140,1327)>F(133,1323)
print("Dimension bound",F(140,1327))
