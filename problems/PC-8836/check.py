"""PC-8836. Finite-grid witnesses, curvature test and local identities."""
import numpy as np
from math import exp, log, sqrt, pi
from scipy.fft import dct
from scipy.special import ndtri

for p in (.404,.426,.448):
    w = 1/(1+exp(-1.8))
    m = -log(w*exp(-p*.6)+(1-w)*exp(p*.6))/sqrt(2)
    std = .022*sqrt(15)*.72
    assert std < .062 and m > .11
    print("slope",3+p,"minimum log residual norm",round(m,7),
          "versus conditional ceiling",round(std,7))
print("at .426 stage standard deviation >=",round(sqrt(.426*2.574/2),7))
assert sqrt(.426*2.574/2)>.74

N=8192
M=N//10
paths=[
 [(800,566,764,27,2157),(2157,407,492,60,3116),(3116,584,606,173,4479)],
 [(713,810,811,36,2370),(2370,782,814,166,4132)]]
for path,cut in zip(paths,(2.4e-9,1.1e-7)):
    occupied=set(range(1,M+1))
    for row in path:
        a,b,c,r,d=row
        assert d==a+b+c+r and d<N
        assert {a,b,c,r}<=occupied and d not in occupied
        occupied.add(d)
        k=np.array(row)
        om=2*np.sin(pi*k/(2*N))
        mismatch=abs(om[:3].sum()-sum(om[3:]))
        assert 1.e-11 < mismatch < cut
        xx=np.arange(N)+.5
        coefficient=np.prod(np.cos(np.outer(k,xx)*pi/N),axis=0).mean()
        assert abs(coefficient-1/16)<1.e-12
        print(row,'absolute mismatch',format(mismatch,'.7g'),
              'cosine mean',round(coefficient,8))
    assert max(occupied)>N//2

# The real cyclotomic representatives have disjoint basis support.
for n in (16,128,1024,8192):
    supports=[p for j in range(1,n) for p in (n-j,n+j)]
    assert len(set(supports))==2*(n-1)
    assert 0<min(supports) and max(supports)<2*n
print('real frequency basis support disjoint up to N =',n)

# Physical early-time test. Work in stretches with nearest-neighbor
# force differences and compare to the modal prediction.
rng=np.random.default_rng(1684)
x=np.arange(N)+.5
omega=2*np.sin(pi*np.arange(N)/(2*N))
def apply(v):
    dx=np.diff(v)
    return np.diff(dx,prepend=0.,append=0.)
# apply is the NEGATIVE bond Laplacian
def project(v):
    return dct(v,type=2,norm='ortho')
def lift(v):
    return dct(v,type=3,norm='ortho')
phase=rng.random(M)*(2*pi)
a=np.zeros(N)
b=np.zeros(N)
a[1:M+1]=sqrt(2*N/M)*np.cos(phase)
b[1:M+1]=sqrt(2*N/M)*np.sin(phase)*omega[1:M+1]
u,v=lift(a),lift(b)
hi=slice(N//2+1,None)
assert np.linalg.norm(project(u**4)[hi])<1.e-10
G=project(-u**3*apply(u**4))
# Check the unique top coefficient using cos(x)^4 cos(x)^3.
top=(sqrt(2/N)*a[M])**7*omega[4*M]**2*sqrt(N/2)/64
assert abs(top-G[7*M])<1.e-11
assert abs(G[7*M])>1.e-13
assert np.linalg.norm(G[7*M+1:])<1.e-9
C=2/(9*N)*np.linalg.norm((omega*G)[hi])**2
for lam in (.05,.12):
    acc=apply(u+lam*u**4)
    fourth=apply(acc+lam*(12*u**2*v**2+4*u**3*acc))
    observed=np.linalg.norm(project(fourth)[hi]/omega[hi])**2/(72*N)
    assert abs(observed/(lam**4*C)-1)<1.e-8
print('early-time coefficient',format(C,'.8g'),'highest mode',7*M)

# Check covariance kernel including the reflection term.
def kernel(d):
    if d==0:return 1.
    t=d*pi/N
    return np.sin(M*t/2)*np.cos((M+1)*t/2)/(M*np.sin(t/2))
for x,y in [(0,0),(3,3),(4,7),(170,171),(8103,8190),(8191,8191)]:
    j=np.arange(1,M+1)
    obs=2*np.mean(np.cos((x+.5)*j*pi/N)*np.cos((y+.5)*j*pi/N))
    assert abs(obs-kernel(x-y)-kernel(x+y+1))<1.e-11
print('well test harmonic union bound',format(N*exp(-.25/.005),'.8g'),
      'normal maximum centering',round(-ndtri(1/N),7))
