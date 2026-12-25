"""Certified phase-polynomial moment calculation. Python 3, standard library."""
from fractions import Fraction as F
from decimal import Decimal, getcontext
getcontext().prec = 44

K,D,N,steps,S=12,12,2**30,32,2**128
den=4*steps
A,E=F(3,4),F(1,8)
mean=A*A+E*E/2
def mul(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[1]*b[0]+a[0]*b[1])
def add(a,b):
    return (a[0]+b[0],a[1]+b[1])
zero=(0,0)
def divnear(a,d):
    return (a+d//2)//d
def accum(v,k,z):
    v[k]=add(v.get(k,zero),z)
def conv(u,v,w):
    for k,z in u.items():
        for l,a in v.items():
            accum(w,k+l,mul(z,a))
def bar(p):
    return {-k:(x,-y) for k,(x,y) in p.items()}
def norm(p,power=0):
    return sum((abs(x)+abs(y))*k**power for k,(x,y) in p.items())

# Integers with implicit denominator S. These approximations ONLY generate a
# trial curve. All error estimates below use the exact differential equation.
def i0(k):
    return -k*k*S+divnear(40*S*k**4,12*N*N)
def c0(k):
    return 2*S-divnear(40*S*k*k,N*N)
def interval(start):
    p=[start]
    dens=[{} for j in range(2*D+1)]
    weighted=[]
    residual=0
    for n in range(3*D+1):
        if n<=D:
            weighted.append({k:(c0(k)*x,c0(k)*y) for k,(x,y) in p[n].items()})
        if n<=2*D:
            for j in range(max(0,n-D),min(D,n)+1):
                conv(p[j],bar(p[n-j]),dens[n])
        cub={}
        # Include all product modes and time coefficients in the residual.
        for j in range(max(0,n-2*D),min(D,n)+1):
            conv(dens[n-j],p[j],cub)
        if n<D:
            rhs={}
            for j in range(n+1):
                conv(dens[n-j],weighted[j],rhs)
            v={}
            for k in range(-K,K+1):
                x,y=p[n].get(k,zero)
                a,b=rhs.get(k,zero)
                a+=i0(k)*x*S**2
                b+=i0(k)*y*S**2
                w=S**3*den*(n+1)
                v[k]=(divnear(-b,w),divnear(a,w))
            p.append({k:z for k,z in v.items() if z!=zero})
        # q_t - i(q_xx+2|q|^2 q) at time degree n, denominator S^3
        modes={}
        for k,(x,y) in cub.items():
            accum(modes,k,(2*y,-2*x))
        if n<=D:
            for k,(x,y) in p[n].items():
                accum(modes,k,(-k*k*y*S**2,k*k*x*S**2))
        if n<D:
            for k,(x,y) in p[n+1].items():
                accum(modes,k,(den*(n+1)*x*S**2,den*(n+1)*y*S**2))
        residual+=norm(modes)
    endpoint={}
    for v in p:
        for k,z in v.items():
            accum(endpoint,k,z)
    b,b2,b4=[F(sum(norm(v,m) for v in p),S) for m in (0,2,4)]
    return endpoint,b,F(residual,S**3),b4/12+b*b*b2

def decimal(f):
    return Decimal(f.numerator)/Decimal(f.denominator)
def upper(f):
    d=10**18
    return str(decimal(F(-(-f.numerator*d//f.denominator),d)))
def fourth(p):
    g={}
    conv(p,bar(p),g)
    return F(sum(x*x+y*y for x,y in g.values()),S**4)
p={0:(int(S*A),0),-1:(int(S*E/2),0),1:(int(S*E/2),0)}
assert fourth(p)==A**4+3*A*A*E*E+3*E**4/8
print("Initial kurtosis",fourth(p)/mean**2)
print("Quadratic coefficient", E**2*(8*A**4-2*A*A+12*A*A*E**2+E**4)/mean**2)
B=R=H=F(0)
for j in range(steps):
    p,b,res,w=interval(p)
    B,R,H=max(B,b),max(R,res),max(H,w)
assert B<2
h2=F(49,N*N)
# exp(6)<405, so (exp(6)-1)/24 < 17.
trunc=17*(R+h2*H)
mesh=17*112*h2
approx=fourth(p)/mean**2
bound=32*(trunc+mesh)/mean**2
print("Trial Wiener norm <=",upper(B))
print("Continuum residual <=",upper(R))
print("Stencil coefficient <=",upper(H))
print("Field truncation error <=",upper(trunc))
print("Field mesh error <=",upper(mesh))
print("Kurtosis approximation",format(decimal(approx),".15f"))
print("Kurtosis absolute error before decimal rounding <=",upper(bound))
unit=10**10
def floor_scaled(x):
    return x.numerator*unit//x.denominator
lo,hi=floor_scaled(approx-bound),-floor_scaled(-approx-bound)
print("Outward enclosure",decimal(F(lo,unit)),decimal(F(hi,unit)))
assert hi-lo<100
