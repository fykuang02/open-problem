"""Quenched sample as bootstrap unit. Use the same fields at all W."""
import numpy as np
from scipy.linalg import eigh
from itertools import combinations
from threadpoolctl import threadpool_limits
threadpool_limits(limits=1)
ws=np.array([1.125,1.5,2.,2.5,3.])
ts=np.r_[0.,np.geomspace(.25,320.,145)]
bs=300

def operators(L):
    states=list(combinations(range(L),L//2))
    ix={sum(1<<i for i in state):j for j,state in enumerate(states)}
    z=np.array([[1. if i in state else -1. for i in range(L)] for state in states])
    zz=(z*np.roll(z,-1,axis=1)).mean(axis=1)
    H=np.zeros((len(z),len(z)))
    for state,col in ix.items():
        for i in range(L):
            j=(i+1)%L
            if z[col,i]!=z[col,j]:
                H[ix[state^(1<<i)^(1<<j)],col]=.5
    return z,zz,H

def curves(index,z,zz,H,u,W):
    D,L=z.shape
    h=zz*(L/4)+z@(W*u/2)
    np.fill_diagonal(H,h)
    ini=np.argsort(abs(h-h.mean()))[:max(1,round(.01*D))]
    E,V=eigh(H,driver="evd",overwrite_a=False,check_finite=False)
    C=V[ini]
    p=C*C
    a=np.exp(-1j*E[:,None]*ts).T
    # Apply V to real/imaginary parts to avoid repeated complex copies.
    A=(C[None,:,:]*a[:,None,:]).reshape((-1,D))
    P=((A.real@V.T)**2+(A.imag@V.T)**2).reshape(len(ts),len(ini),D)
    one=P@z
    I=(one*z[ini]).mean(axis=(1,2))
    corr=(P@zz).mean(axis=1)-(one*np.roll(one,1,axis=2)).mean(axis=(1,2))
    pdiag=p@(V*V).T
    M=pdiag@z
    ibar=(M*z[ini]).mean()
    prod=(M*np.roll(M,1,axis=1)).mean()
    naive=(pdiag@zz).mean()-prod
    # In each eigenstate superposition, extra nonzero-frequency pairings
    # give tr(Z_i rho_diag Z_j rho_diag) minus its a=b contribution.
    q=(V*V).T@z
    diag_term=(p*p)@((q*np.roll(q,-1,axis=1)).mean(axis=1))
    c0=(z@np.roll(z,1,axis=1).T)/L
    exchange=0.
    for w in p:
        Y=(V*w)@V.T
        exchange+=np.sum(Y*Y*c0)
    delta=diag_term.mean()-exchange/len(ini)
    if index==0:
        direct=0.
        for i in range(L):
            X=(V.T*z[:,i])@V
            Y=(V.T*z[:,(i+1)%L])@V
            XY=X*Y
            np.fill_diagonal(XY,0.)
            direct-=((p@XY)*p).sum()/len(ini)/L
        assert abs(delta-direct)<2e-11
    assert abs(I[0]-1)<1e-10 and abs(corr[0])<1.e-10
    return np.array([I-ibar,corr-(naive+delta),corr-naive]),delta,naive+delta,.5*(1-zz[ini].mean())

def crossing(x,t):
    # A crossing means first sampled reversal relative to the sample's t=0 sign.
    shape=x.shape[:-1]
    x=x.reshape(-1,len(t))
    rev=(x*x[:,[0]]<=0)
    k=rev.argmax(axis=1)
    i=np.arange(len(x))
    left=x[i,k-1]
    right=x[i,k]
    z=t[k-1]+(t[k]-t[k-1])*left/(left-right+1.e-99)
    return np.where(k==0,np.inf,z).reshape(shape)

def med(x):
    return np.quantile(x,[.1,.5,.9],method='inverted_cdf',axis=0)

def fmt(x):
    return ' '.join(f'{s:.3f}' for s in x)
results=[]
print('L Nfields W offset I full [q10 med q90] C full [q10 med q90] Cprod coarseI coarseC Cbar wall-density early-quadratic-estimate')
for L,ns in [(6,512),(8,256),(10,96),(12,24)]:
    rng=np.random.default_rng(504292+L)
    us=rng.uniform(-1,1,(ns,L))
    z,zz,H=operators(L)
    fields=[]
    for j,u in enumerate(us):
        fields.append([curves(j,z,zz,H,u,W) for W in ws])
    paths=np.array([[v[0] for v in row] for row in fields])
    cbar=np.array([[v[2] for v in row] for row in fields]).mean(axis=0)
    walls=np.array([[v[3] for v in row] for row in fields]).mean(axis=0)
    offset=np.array([[v[1] for v in row] for row in fields]).mean(axis=0)
    average=paths.mean(axis=0)
    main=crossing(average,ts)
    coarse=crossing(average[:,:,::2],ts[::2])
    draws=rng.multinomial(ns,np.full(ns,1/ns),size=bs)/ns
    boot=crossing((draws@paths.reshape(ns,-1)).reshape(bs,*average.shape),ts)
    results.append(boot[:,:,:2])
    for j,W in enumerate(ws):
        print(L,ns,W,f'{offset[j]:.6f}',fmt([main[j,0],*med(boot[:,j,0]),main[j,1],*med(boot[:,j,1]),main[j,2],*coarse[j,:2],cbar[j],walls[j],np.sqrt(-cbar[j]/walls[j])]))
# Paired residual comparison for log-time fits, by W. Ties are split.
print('W I and C: complete resamples, fraction preferring power, median log-power slope')
y=np.array(results)
Ls=np.array([6,8,10,12])
def compare(Y,x):
    Y=Y-Y.mean(axis=1)[:,None]
    x=x-x.mean()
    b=(Y@x)/(x@x)
    return np.sum((Y-b[:,None]*x)**2,axis=1),b
for j,W in enumerate(ws):
    vals=[]
    for i in [0,1]:
        Y=np.log(y[:,:,j,i].T)
        Y=Y[np.isfinite(Y).all(axis=1)]
        if len(Y):
            u,slope=compare(Y,np.log(Ls))
            v,_=compare(Y,Ls)
            vals.extend((len(Y),np.mean((u<v)+.5*(u==v)),np.median(slope)))
    print(W,fmt(vals))

print('L, number uncensored, positive profiles (if any), median d(log t_I)/dW fitted, fraction at Wc endpoints low/high, median Wc')
candidates=np.r_[np.arange(3.05,8.,.05),[9.,12.,18.,30.,60.,120.]]
for i,L in enumerate(Ls):
    Y=np.log(y[i,:,:,0])
    Y=Y[np.isfinite(Y).all(axis=1)]
    if len(Y)<10:
        print(L,len(Y),'too few complete curves')
        continue
    _,slope=compare(Y,ws)
    C=-np.log(candidates[:,None]-ws)
    C-=C.mean(axis=1)[:,None]
    C/=np.linalg.norm(C,axis=1)[:,None]
    # Profile over a nonnegative exponent and a free intercept.
    scores=(Y-Y.mean(axis=1)[:,None])@C.T
    best=scores[scores.max(axis=1)>1.e-10].argmax(axis=1)
    if not len(best):
        print(L,len(Y),format(np.median(slope),".3f"),"no positive fitted exponent")
        continue
    print(L,len(Y),len(best),fmt([np.median(slope),np.mean(best==0),np.mean(best==len(candidates)-1),np.median(candidates[best])]))
