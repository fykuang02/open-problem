"""Certificate for PC-851. Standard Python, rational bounds and integer powers."""
from fractions import Fraction as F
from math import isqrt
b=F(135,1000)
B=b**3
K=F(2642,100000)
S=10**15
# lower total mass x 1000, selected count, radius x 1000, time x 100
rows=[(1000,0,0,0),(4900,4,450,141),(5400,4,645,215),
      (5700,4,731,252),(5900,5,623,288),(6100,5,703,321),
      (6250,5,739,347),(6400,5,834,393),(6500,5,873,413),
      (6600,6,765,434),(6700,6,841,475),(6800,6,896,510),
      (6900,6,942,542),(7000,6,981,565),(7048,0,0,0)]
def ceildiv(a,b):return (a+b-1)//b
def root(a,b,n):
    # upward n-th root of a/b. Verify by integers.
    assert a>=0 and b>0
    if not a:return 0
    y=int((a/b)**(1/n))
    while y**n*b<a:y+=1
    while (y-1)**n*b>=a:y-=1
    return y
def radical(a,n):
    return F(root(a.numerator*S**n,a.denominator,n),S)
def mass(j,r):
    budget=F(788,100)-19*b
    total=F(1)
    for cap in [F(1)]*j+[r]*(19-j):
        z=min(cap,b+budget)
        total+=z**3
        budget-=z-b
    return total
def geometry(L,U):
    p=[min(i,U-(20-i)*B) for i in range(1,20)]
    h=[x*(1+F(156,1000)*(1-x/U)) for x in p]
    g=F(2457,1000)*sum(h)+F(1229,1000)*U
    z=max(0,(L-1-19*B)/(1-B))
    penalty=h[0]
    for v in sorted([h[-1]]+[a+c for a,c in zip(h,h[1:])]):
        penalty+=v*min(1,z)
        z=max(0,z-1)
    assert z==0
    return g-F(42,100)*penalty
def hi(y):
    return isqrt(y)+int(isqrt(y)**2<y)
def pot(w):
    return isqrt(w**5//S)
def advance(w,z,c):
    return min(root(z**4*S,1,5),w+ceildiv(c*hi(max(0,z*z-pot(w))),100000))
def impulse(r,j,T):
    if not T:return F(0)
    w=[0]
    for _ in range(T): w.append(advance(w[-1],S,797))
    for k in range(j):
        z=v=0
        C=1144
        D=1207 if k==j-1 else 915
        c=root(C**10*r.denominator**13,r.numerator**13,10)
        d=root(D**10*r.denominator**13,r.numerator**13,10)
        for i in range(1,T+1):
            Y=pot(w[i])+1
            dz=root(max(0,Y-z*z)**3,S,5)
            z=min(hi(Y),z+ceildiv(c*dz,100000))
            v=advance(v,z,d)
            w[i]=v
    return F(151*sum(hi(ceildiv(t**3,S)) for t in w[1:]),10000*S)
assert mass(19,1)<F(7048,1000)
assert F(797,1000)**5>F(4,5)**2/2
assert F(915,1000)**5>F(4,5)**2 and F(1207,1000)**5>F(4,5)**2*4
assert F(1144,1000)**5>F(5,4)**3 and F(151,100)**5>F(5,4)**3*4
for i in range(3):
    assert (F(2457,1000)-F(42,100)*i)**3>=i+(2-i)/b
assert F(1229,1000)**3>1/(4*b)
assert (F(355,113)**2/4-2)/3<F(156,1000)
assert K**5>F(125,16)*F(175,10000)**5
assert F(2457,1000)*19*F(705,100)/4<83
assert (150*K-1-6*K)**2>F(11,7)**2*19*F(2,3)*K*radical(K**2,3)*83
for (l,j,h,T),(u,*_) in zip(rows,rows[1:]):
    L=F(l,1000);U=F(u,1000);r=F(h,1000)
    if j:assert mass(j-1,r)<L
    I=impulse(r,j,T)
    G=geometry(L,U)
    margin=F(999,1000)**2/(2*K)+F(999,1000)*F(T,100)-radical(K**2,3)*G
    print(l,'I ceiling per million',ceildiv(I.numerator*10**6,I.denominator),
          'margin floor per 1000',int(margin*1000))
    assert I<F(1,1000) and margin>0
