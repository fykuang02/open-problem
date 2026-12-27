"""Post-transient study. Resample entire field realizations."""
import numpy as np
from scipy.linalg import eigh
from itertools import combinations
from threadpoolctl import threadpool_limits
threadpool_limits(limits=1)
ws=np.array([1.125,1.5,2.,2.5,3.])
weak=False
seed=504292
prefix=np.geomspace(.25,320.,217)
ts=np.r_[0.,prefix,320.*(320./.25)**(np.arange(1,175)/216.)]
print("log grid",len(ts)-1,"positive points, final time",ts[-1],flush=True)
bs=500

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
    return np.array([I-ibar,corr-(naive+delta),corr-naive])
def crossing(a,t,up):
    arr=a.reshape(-1,len(t))
    mask=(arr[:,:-1]<0)&(arr[:,1:]>=0) if up else (arr[:,:-1]>0)&(arr[:,1:]<=0)
    idx=mask.argmax(axis=1)
    loc=np.arange(len(arr))
    A,B=arr[loc,idx],arr[loc,idx+1]
    x=t[idx]+(t[idx+1]-t[idx])*A/np.where(A!=B,A-B,1)
    return np.where(mask.any(axis=1),x,np.inf).reshape(a.shape[:-1])
def roots(a,t):
    return np.stack([crossing(a[...,i,:],t,i==1) for i in range(a.shape[-2])],axis=-1)
def quant(v):
    return np.quantile(v,[.1,.5,.9],method="inverted_cdf")
def fmt(v):return ' '.join(f"{x:.4f}" for x in v)
results=[]
print('L samples W  I [10 50 90]  Creturn [10 50 90]  C_early_naive [10 50 90]  Cearly  Creturn_coarse  misses_in_500')
for L,ns in [(6,512),(8,256),(10,112),(12,32)]:
    rng=np.random.default_rng(seed+L)
    us=rng.uniform(-1,1,(ns,L))
    z,zz,H=operators(L)
    paths=np.array([[curves(index,z,zz,H,u,W) for W in ws] for index,u in enumerate(us)])
    mean=paths.mean(axis=0)
    main=roots(mean,ts)
    coarse=roots(mean[...,::2],ts[::2])
    early=crossing(mean[:,1,:],ts,False)
    draw=rng.multinomial(ns,np.full(ns,1/ns),size=bs)/ns
    boot=roots((draw@paths.reshape(ns,-1)).reshape(bs,*mean.shape),ts)
    results.append(boot)
    for j,W in enumerate(ws):
        assert early[j]<main[j,1]
        print(L,ns,W,' '.join(fmt([main[j,i],*quant(boot[:,j,i])]) for i in range(3)),fmt([early[j],coarse[j,1]]),np.isinf(boot[:,j,1]).sum(),flush=True)
        if weak:
            for i,name in enumerate(["I","C"]):
                ratios=boot[:,j,i]/boot[:,j,2]
                print(name+'/tau',fmt([main[j,i]/main[j,2],*quant(ratios)]))
y=np.array(results)
Ls=np.array([6,8,10,12])
def compare(Y,x):
    Y=Y-Y.mean(axis=1)[:,None]
    x=x-x.mean()
    b=(Y@x)/(x@x)
    return np.sum((Y-b[:,None]*x)**2,axis=1),b
if weak:
    print('log-log slopes of paired ratios, bootstrap quantiles')
    for i,name in enumerate(['I','C']):
        logy=np.log((y[:,:,0,i]/y[:,:,0,2]).T)
        logy=logy[np.isfinite(logy).all(axis=1)]
        print(name,len(logy),fmt(quant(compare(logy,np.log(Ls))[1])))
else:
    print('W C: complete resamples, fraction preferring power, log-power slope quantiles')
    for j,W in enumerate(ws):
        Y=np.log(y[:,:,j,1].T)
        Y=Y[np.isfinite(Y).all(axis=1)]
        if len(Y):
            u,slope=compare(Y,np.log(Ls))
            v,_=compare(Y,Ls)
            print(W,len(Y),fmt([np.mean((u<v)+.5*(u==v)),*quant(slope)]))
    print("L slope d(log return)/dW, paired common draws, bootstrap counts & quantiles")
    for i,L in enumerate(Ls):
        Y=np.log(y[i,:,:,1])
        Y=Y[np.isfinite(Y).all(axis=1)]
        if len(Y):print(L,len(Y),fmt(quant(compare(Y,ws)[1])))

