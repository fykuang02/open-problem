"""PC-6522 deterministic examples. All angular frequencies use isolated decay units."""
import cmath
import math
from random import Random


def solve(a, row):
    n = len(a)
    b = [r[:] + [float(i == row)] for i,r in enumerate(a)]
    for i in range(n):
        j = max(range(i,n), key=lambda j: abs(b[j][i]))
        b[i],b[j]=b[j],b[i]
        den = b[i][i]
        assert abs(den)>1e-12
        b[i]=[v/den for v in b[i]]
        for k in range(n):
            if i!=k:
                q=b[k][i]
                b[k]=[y-q*x for x,y in zip(b[i],b[k])]
    return [r[-1] for r in b]


def matrix(R,L,a,w,p,omega,s):
    n=len(w)
    return [[(s+(R[i]+L[i]+a[i])/2+1j*(w[i]-omega) if i==j else
             math.sqrt((R if i>j else L)[i]*(R if i>j else L)[j])*
             cmath.exp(1j*abs(p[i]-p[j]))) for j in range(n)] for i in range(n)]


def transfer_ratio(R,L,p,m):
    # Standard transfer matrices for the interior and all free segments.
    A,B,C,D=1,0,0,1
    for j in range(1,len(R)):
        phase=cmath.exp(1j*(p[j]-p[j-1]))
        A,B,C,D=A*phase,B*phase,C/phase,D/phase
        if j==len(R)-1:break
        z=m[j][j]
        forward=1-R[j]/z
        reverse=1-L[j]/z
        rho=-math.sqrt(R[j]*L[j])/z
        q=forward*reverse-rho*rho
        A,B,C,D=((q*A+rho*C)/reverse,(q*B+rho*D)/reverse,
                 (C-rho*A)/reverse,(D-rho*B)/reverse)
    return math.sqrt(R[0]*R[-1]/(L[0]*L[-1]))*(A*D-B*C)


def ratio(R,L,a,w,p,omega,s):
    m=matrix(R,L,a,w,p,omega,s)
    f=solve(m,0)[-1]
    b=solve(m,len(w)-1)[0]
    v=math.sqrt(R[0]*R[-1]/(L[0]*L[-1]))
    for j in range(1,len(w)-1):
        z=m[j][j]
        v*=(z-R[j])/(z-L[j])
    tv=transfer_ratio(R,L,p,m)
    assert abs(tv-v)<1e-8*max(1,abs(v))
    return abs(f-v*b)/max(abs(f),abs(v*b),1e-18),f,b


g=Random(6522)
worst=0
for n in range(2,10):
    for _ in range(75):
        r,l,a=([g.uniform(.1,.8) for j in range(n)] for k in range(3))
        w=[g.uniform(-.6,.6) for j in range(n)]
        p=sorted(g.uniform(0,20) for j in range(n))
        e,*_=ratio(r,l,a,w,p,g.uniform(-.5,.5),g.uniform(.02,1))
        worst=max(worst,e)
assert worst<1e-8
print('600 heterogeneous endpoint solves: relative errors < 1e-8')
print('transfer determinant including endpoints agrees within 1e-8 * max(1,|ratio|)')

r,l,loss=.72,.08,.20
u=math.sqrt(r*l)
print('pair rates',1+2*u,1-2*u)
print('pair HBT opposite/same at pi/3',round(math.cos(math.pi/3)**2,3))
for s in [0,.1,.22,.5]:
    h=loss+2*s
    A,B=abs(h-r+l)/2,(h+r-l)/2
    # Two resonant internal dots, centered at zero. Integrate by midpoint.
    band=12
    n=24000
    def logpart(x):
        return 2*math.log((x*x+B*B)/(x*x+A*A))
    middle=2*sum(logpart((j+.5)*band/n) for j in range(n))*band/n
    if A<1e-12:
        # Integrate the singular -4 log x analytically on both halves.
        middle=4*sum(math.log(((j+.5)*band/n)**2+B*B) for j in range(n))*band/n
        middle-=8*band*(math.log(band)-1)
    full=4*math.pi*min(h,r-l)
    bound=4*h*(r-l)/band
    print(f's={s:.2f} full={full:.6f} midpoint={middle:.6f} tailcap={bound:.6f}')
    assert -1e-8<=full-middle<=bound+1e-8

for n in [2,3,4,5,6]:
    err,f,b=ratio([r]*n,[l]*n,[loss]*n,[0.]*n,[1.1*j for j in range(n)],0.,0.)
    power=abs(f/b)**2
    print(n,f'power ratio {power:.7f}',f'forward {abs(f):.6f}',f'reverse {abs(b):.6f}')
    assert err<1e-11

# Critical interior dot. Endpoint test without dividing by zero.
err,f,b=ratio([r]*3,[l]*3,[loss,r-l,loss],[0]*3,[0.,.7,2.1],0.,0.)
assert abs(f)<1e-12 and abs(b)>1e-3
print('critical interior forward zero, reverse finite')
