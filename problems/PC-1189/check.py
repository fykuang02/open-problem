"""Reproducible simulated Pauli batches and boundary-potential integration."""
import numpy as np

rng=np.random.default_rng(1189)
n,nr,r,w=16,8,5,6
N=8_000_000
beta,J=3.,1.
t=.72
a=np.full(n+nr-1,.18)
a[n-1]=t
h=np.diag(.1*(-1.)**np.arange(n+nr))+np.diag(a,1)+np.diag(a,-1)
hs=h[:n,:n]
assert np.max(np.sum(abs(h),axis=1))<=J+1e-14
def fn(x,f):
    e,V=np.linalg.eigh(x)
    return (V*f(e))@V.T
def L(x):
    return np.logaddexp(0,-np.linalg.eigvalsh(x)).sum()
def fit(x):
    assert np.max(abs(np.linalg.eigvalsh(x)))<1
    return fn(x,lambda z:2*np.arctanh(z))
def nuclear(x):
    return np.linalg.svd(x,compute_uv=False).sum()
def loss(x,y):
    u=fn(-x/2,np.exp)
    return -np.expm1(2*np.log1p(np.sqrt(np.linalg.eigvalsh(u@fn(-y,np.exp)@u))).sum()-L(x)-L(y))

W0=fn(beta*hs/2,np.tanh)
W=fn(beta*h/2,np.tanh)[:n,:n]
K=fit(W)
M=1024
tail=1/(4*np.pi**3*(2*M-1)**2)
b=np.eye(n)[:,-1]
for om in (2*np.arange(M)+1)*np.pi:
    v=np.linalg.solve(beta*hs-1j*om*np.eye(n),b)
    tail+=np.linalg.norm(v)*np.linalg.norm(v[:-r])/om
tail*=8*(beta*t)**2
D=W-W0
D[-r:,-r:]=0
assert nuclear(D)<tail
print(f"n={n} beta={beta} hopping={t} observed width={r} fitted width={w}")
print(f"tail nuclear actual={nuclear(D):.9f} bound={tail:.9f}")
eps=np.sqrt(2*np.log(r*(r+1)/.005)/N)
eF=tail+r*eps
e1=tail+r**1.5*eps
lip=2/(1-(np.tanh(beta*J/2)+eF)**2)
assert np.tanh(beta*J/2)+eF<1
records=[]
for rep in range(12):
    Y=W0.copy()
    for i in range(n-r,n):
        for j in range(i,n):
            Y[i,j]=Y[j,i]=2*rng.binomial(N,(1+W[i,j])/2)/N-1
    Z=fit(Y)
    Khat=beta*hs.copy()
    Khat[-w:,-w:]=Z[-w:,-w:]
    dF=eF*lip+np.linalg.norm(Khat-Z)
    d1=e1*lip+nuclear(Khat-Z)
    cert=-np.expm1(-dF*dF/16)
    lower=max(0,np.max(abs(Y-W0))-eps)**2/4
    actual=loss(K,Khat)
    assert abs(Y-W).max()<=eps and actual<cert<lower
    assert nuclear(K-Khat)<d1
    records.append([actual,cert,lower,d1])
print(f"per fit shots={N*r*(r+1)//2} eps={eps:.9f}")
print(f"baseline actual infidelity={loss(K,beta*hs):.9f}")
for j,x in enumerate(["actual loss","loss upper","baseline lower","K nuclear upper"]):
    z=np.array(records)[:,j]
    print(f"12 fits {x} range [{z.min():.9f}, {z.max():.9f}]")

# Scalar calibration. Only the synthetic occupation source and final audit
# access the full matrix. Fitting uses known system data and hopping bounds.
T,m,batch,step=512.,4096,20_000,.15
d=h[n-1,n-1]
b2=t*t+.18**2
def project(z):
    en,U=np.linalg.eigh(z)
    return en,U[...,n-1,:]**2
def energies(z,beta):
    e=np.linalg.eigvalsh(z)
    return (e/(1+np.exp(beta*e))).sum()
z=np.broadcast_to(h,(m,len(h),len(h))).copy()
q=(1+T)**(1/m)
grid=np.expm1(np.log1p(T)*np.arange(m+1)/m)
width=np.diff(grid)
mid=grid[:-1]+width/2
z[:,n-1,n-1]+=mid
values,weights=project(z)
est,allow=[],[]
for beta0 in (beta-step,beta,beta+step):
    occ=(weights*np.exp(-np.logaddexp(0,beta0*values))).sum(axis=1)
    shots=rng.binomial(batch,occ)
    f=beta0*(width@shots)/batch
    true=L(beta0*h)-L(beta0*h[n:,n:])-L(beta0*hs[:-1,:-1])
    tail=2*beta0*b2/(T+d)+np.log1p(np.exp(-beta0*(T+d)/2))
    pmax=np.ones(m)
    use=mid+d>0
    x=mid[use]+d
    pmax[use]=np.minimum(1,4*b2/x**2+np.exp(-beta0*x/2))
    assert np.all(occ<=pmax)
    var=beta0**2*(width**2@pmax)/batch
    l=np.log(6/.005)
    quad=(q-1)*(beta0+np.log(2)+beta0*(abs(d)+np.sqrt(b2)))/2
    error=tail+quad+np.sqrt(2*l*var)+2*l*beta0*width.max()/(3*batch)
    assert abs(f-true)<error
    est.append(f)
    allow.append(error)
    print(f"beta={beta0:.2f} residual={f:.8f} error={abs(f-true):.8f} bound={error:.8f}")
Uhat=energies(hs[:-1,:-1],beta)-(est[2]-est[0])/(2*step)
U0=energies(h,beta)-energies(h[n:,n:],beta)
du=(allow[2]+allow[0])/(2*step)+step/(beta-step)**2
assert abs(Uhat-U0)<=du
print(f"scalar shots={3*m*batch} energy error={abs(Uhat-U0):.8f} bound={du:.8f}")
print(f"mean force operator bound (last fit)={(2*d1+allow[1])/beta:.8f}")
