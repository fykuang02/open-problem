"""Matched coarse time windows with independent signed Wigner replicas."""
import numpy as np
from scipy.linalg import expm
from scipy.special import eval_genlaguerre,eval_laguerre
from scipy.stats import qmc
from threadpoolctl import threadpool_limits
threadpool_limits(1)
h=np.array([[0,-1,-.35],[-1,.6,-.7],[-.35,-.7,-.4]])
b=np.array([0,np.sqrt(.7),1j*np.sqrt(.3)])
d=np.array([0,np.sqrt(.3),-1j*np.sqrt(.7)])

def draw(N,seed,dt,power=14):
    rng=qmc.Sobol(6,scramble=True,seed=seed)
    v=rng.random_base2(power)
    sd=(N+1)/2.
    coords=np.sqrt(-np.log1p(-v[:,:3])*np.array([.5,sd,.5]))*np.exp(2j*np.pi*v[:,3:])
    a,q,w=coords.T
    weight=(2*sd*np.exp(-(2-1/sd)*abs(q)**2)*(-1)**(N-1)*2*q/np.sqrt(N)*
            eval_genlaguerre(N-1,1,4*abs(q)**2)*2*w.conj())
    alpha=a[:,None]*np.array([1.,0.,0.])+q[:,None]*b+w[:,None]*d

    steps=round(.125/dt)
    shift=expm(-1j*dt*h/2)
    counts=[]
    for j in range(96):
        for _ in range(steps if j==0 else 2*steps):
            alpha=alpha@shift
            alpha*=np.exp(-1j*dt*6./N*(abs(alpha)**2-1))
            alpha=alpha@shift
        x=4*abs(alpha[:,0])**2
        p=2*np.exp(-x/2)
        prev=np.zeros_like(p)
        vals=[]
        for n in range(2*N+1):
            vals.append(np.dot(p,weight)/len(v))
            prev,p=p,((x-2*n-1)*p-n*prev)/(n+1)
        counts.append(vals)
    return np.array(counts)


N=24
t=np.arange(.125,24,.25)
w=13*.6*np.exp(-.6*t)*(1-np.exp(-.6*t))**12*.25
print("N dt batch through_N through_2N mean_norm_through_N")
for idx,dt in enumerate([.025,.0125]):
    for batch in range(3):
        a=np.array([draw(N,3260+batch*4+i,dt) for i in range(4)])
        def cross(y):
            return ((abs(y.sum(0))**2).sum(-1)-(abs(y)**2).sum(-1).sum(0))/12
        Q=cross(a[:,:,:N+1])@w
        large=cross(a)@w
        mean=cross(np.einsum('t,rtc->rc',w,a[:,:,:N+1]))
        print(N,dt,batch,*('%.8f'%y for y in [Q,large,mean]),flush=True)
