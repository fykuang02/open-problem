"""Audits the truncated generator and the two-dimensional extreme prefactor."""
import itertools
import math
import statistics
import numpy as np

n=4
D=.7
omega=3.2
P=np.eye(n)-np.ones((n,n))/n
basis=[()] + [m for k in range(1,5) for m in itertools.combinations_with_replacement(range(n),k)]
index={m:i for i,m in enumerate(basis)}
kappa=1j*omega-D/n
def generator(lam):
    L=kappa*np.eye(len(basis))
    for col,m in enumerate(basis):
        L[col,col]-=lam*len(m)
        for t,i in enumerate(m):
            for u,j in enumerate(m):
                if u!=t:
                    a=tuple(r for h,r in enumerate(m) if h not in (u,t))
                    L[index[a],col]+=D*P[i,j]
            if len(m)>2:
                continue
            rest=m[:t]+m[t+1:]
            for j in range(n):
                for s in range(4):
                    a=tuple(sorted(rest+(i,)*(3-s)+(j,)*s))
                    L[index[a],col]+=lam*(-1)**s*math.comb(3,s)/(6*n)
    return L

f=np.zeros(len(basis),dtype=complex)
for k in range(1,5):
    f[index[(0,)*k]]=1j**k/math.factorial(k)
prev=1.
for lam in (32.,128.,512.):
    L=generator(lam)
    g=np.r_[0.,np.linalg.solve(-L[1:,1:],f[1:])]
    a=(L@g)[0]
    assert np.max(abs((L@g+f)[1:]))<1e-12
    linear=abs(lam*g[index[(0,)]]-1j)
    assert linear<prev/2 and linear*lam<6
    prev=linear
    # Independently evaluate the untruncated sine generator.
    def error(x):
        u=x*np.array([1.,-.2,-.3,-.5])
        b=np.sin(u[None,:]-u[:,None]).mean(axis=1)
        total=0j
        for c,m in zip(g,basis):
            total+=kappa*c*math.prod(u[q] for q in m)
            for j,p in enumerate(m):
                total+=lam*b[p]*c*math.prod(u[q] for i,q in enumerate(m) if i!=j)
                for k,r in enumerate(m):
                    if j!=k:
                        total+=D*P[p,r]*c*math.prod(u[q] for i,q in enumerate(m) if i not in (j,k))
        return abs(total-a+np.expm1(1j*u[0]))
    errors=[error(x) for x in (.2,.1,.05,.025)]
    ratios=[x/y for x,y in zip(errors,errors[1:])]
    assert min(ratios)>28 and max(ratios)<36
    print("lambda",int(lam),"linear error",round(float(linear),7),"halving ratios",*[round(float(r),5) for r in ratios])

# One cycle of the rotating projection and exact Gaussian endpoint quantiles.
t=2*math.pi*np.arange(512)/512
Q=np.stack((-np.sin(t),np.cos(t)))
assert np.max(abs(Q@Q.T/len(t)-.5*np.eye(2)))<1e-12
R=1.
v=1.25
d=.2
c=(R-d)**2/(8*D*v*v)
assert math.isclose(d+2*v*math.sqrt(2*D*c),R)
ratios=[]
for m in (10**3,10**5,10**7,10**9):
    units=statistics.NormalDist().inv_cdf(.5**(1/m))
    ratios.append(units/math.sqrt(2*math.log(m)))
assert 0<min(ratios)<max(ratios)<1 and ratios==sorted(ratios)
print("median directional maximum / asymptotic scale",*[round(r,7) for r in ratios])
print("first-contact c for example",round(c,9))
