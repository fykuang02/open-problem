import numpy as np
from scipy.linalg import expm
h=np.array([[0,-1,-.35],[-1,.6,-.7],[-.35,-.7,-.4]])
b=np.array([0,np.sqrt(.7),1j*np.sqrt(.3)])
d=np.array([0,np.sqrt(.3),-1j*np.sqrt(.7)])
def finite_time(g,dt=.025,T=120.):
    u=b.copy()
    v=np.array([1.,0,0])+0j
    H=expm(-1j*dt*h/2)
    logs=[]
    for it in range(round(T/dt)):
        u,v=H@u,H@v
        z=np.exp(-1j*dt*g*abs(u)**2)
        v=z*(v-2j*dt*g*u*(np.conj(u)*v).real)
        u,v=H@(u*z),H@v
        r=np.linalg.norm(v)
        v /= r
        logs.append(np.log(r))
    return np.sum(logs)/T

from itertools import product

from math import comb
from scipy.special import eval_genlaguerre, eval_laguerre
from scipy.stats import qmc
N=6
g=6.
T=3.
basis=[(i,j,N-i-j) for i in range(N+1) for j in range(N+1-i)]
D=len(basis)
H=np.zeros((D,D),complex)
r=np.zeros(D,complex)
s=r.copy()
for i,v in enumerate(basis):
    H[i,i]=g*sum(x*(x-1) for x in v)/(2*N)
    for j,k in product(range(3),repeat=2):
        if v[k]==0:
            continue
        w=list(v)
        w[k]-=1
        w[j]+=1
        H[basis.index(tuple(w)),i]+=h[j,k]*np.sqrt(v[k]*w[j])
    if v[0]==0:
        j=v[1]
        r[i]=np.sqrt(comb(N,j))*b[1]**j*b[2]**(N-j)
        s[i]=r[i]/np.sqrt(N)*(j*d[1]/b[1]+(N-j)*d[2]/b[2])
assert np.allclose(np.array([r,s]).conj()@np.array([r,s]).T,np.eye(2))
assert np.allclose(H,H.conj().T)
u=expm(-1j*T*H)
r,s=u@r,u@s
label=np.array(basis)[:,0]
z=np.conj(r)*s
def collect(v):
    return np.array([v[label==i].sum() for i in range(N+1)])
def total(v):
    return np.sum(abs(v)**2)
M=collect(z)
X=total(M)
ref=collect((abs(r)**2+abs(s)**2)/2)
def purity(t):
    state=(r+s*np.exp(1j*t))/np.sqrt(2)
    return total(collect(abs(state)**2))
phaseavg=np.mean([purity(2*np.pi*k/3) for k in range(3)])
assert abs(M.sum())<1e-12
assert abs(phaseavg-total(ref)-X/2)<1e-12
print('exact exchange',round(X,7),'distinct output piece',round(X-total(z),7))

def twa(seed,power=14,steps=100):
    v=qmc.Sobol(6,scramble=True,seed=seed).random_base2(power)
    sd=(N+1)/2.
    coords=np.sqrt(-np.log1p(-v[:,:3])*np.array([.5,sd,.5]))*np.exp(2j*np.pi*v[:,3:])
    a,q,w=coords.T
    # Wigner of |s><r| divided by the sampling density.
    weight=(2*sd*np.exp(-(2-1/sd)*abs(q)**2)*(-1)**(N-1)*2*q/np.sqrt(N)*
            eval_genlaguerre(N-1,1,4*abs(q)**2)*2*w.conj())
    alpha=a[:,None]*np.array([1.,0.,0.])+q[:,None]*b+w[:,None]*d
    dt=T/steps
    shift=expm(-1j*dt*h/2)
    for _ in range(steps):
        alpha=alpha@shift
        alpha*=np.exp(-1j*dt*g/N*(abs(alpha)**2-1))
        alpha=alpha@shift
    I=abs(alpha[:,0])**2
    return np.array([np.mean(weight*2*(-1)**n*eval_laguerre(n,4*I)*np.exp(-2*I))
                     for n in range(20)])

print('finite-time tangent growth at 120 and 240',
      [round(finite_time(g,T=t),4) for t in (120,240)])
for steps in [80,160]:
    Mtw=np.array([twa(j,power=15,steps=steps) for j in [71,91,111,151]])
    for top in (6,19):
        a=Mtw[:,:top+1]
        estimate=(total(a.sum(axis=0))-total(a))/12
        print('steps',steps,'last count',top,'exchange projection',round(float(estimate),5),
              'replica rms spread',round(np.linalg.norm(a-a.mean(axis=0))/2,4))

from scipy.integrate import quad
from scipy.special import sici
for x in [.25,1.,3.]:
    r0=.7
    p=4/(3*(N+3))
    delta=.3
    J0=np.pi/2-sici(x)[0]
    Jr=quad(lambda z:(x/z)**r0/z,x,np.inf,weight='sin',wvar=1.)[0]
    expected=-2/np.pi*(p*J0+delta*Jr)
    Z=1000.
    def envelope(z):
        w=np.clip(2*z/Z-1,0.,1.)
        cut=1-10*w**3+15*w**4-6*w**5
        return cut*(p*np.log(z/x)+delta*(1-(x/z)**r0)/r0)
    actual=2/np.pi*quad(envelope,x,Z,weight='cos',wvar=1.,limit=600)[0]
    assert abs(actual-expected)<2e-5
    print('x',x,'scaled encounter term',round(float(expected),6))
