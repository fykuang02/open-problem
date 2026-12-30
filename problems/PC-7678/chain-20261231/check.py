import numpy as np
for w,d in [(8,2),(16,2),(24,3),(32,4),(48,5),(48,20),(64,48)]:
    # K=2w and a=2w-d
    t=np.arange(w)
    T=(t[None,:]>=t[:,None]-d+1).astype(float)
    E,U=np.linalg.eig(T)
    i=np.argmax(E.real)
    lam=E[i].real
    r=U[:,i].real.copy()
    r/=r.sum()
    assert r.min()>0
    l=r[::-1]
    B=l@r
    Q=T@T
    P=l[:,None]*Q*r[None,:]/(lam**2*B)
    assert abs(P.sum()-1)<1e-7
    cond=P/(l*r/B)[:,None]
    nz=P>0
    assert abs((P[nz]*np.log(Q[nz])).sum()-2*np.log(lam)-(P[nz]*np.log(cond[nz])).sum())<1e-7
    c=lam**2*B
    gain=np.maximum(0,2*w+t[None,:]-t[:,None]-2*(2*w-d)-1)
    v=np.sum(P*Q)+(l@(T*gain)@r)/(lam*B)
    b=2*np.e*w/d*np.exp(-(w-2*d)/(np.e*d))
    assert 0<c/v<min(b,1)
    print(w,d,'retained',round(c/v,8),'bound',round(b,8))
