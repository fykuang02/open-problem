"""Synthetic transition vectors, exact continuity, no ETH sampling assumption."""
import numpy as np
rng=np.random.default_rng(827)
for L in [11,28,61]:
    for ring in [False,True]:
        grad=np.roll(np.eye(L),-1,axis=0)-np.eye(L)
        if not ring: grad=grad[:-1]
        x=np.arange(L)[:,None]
        k=np.arange(1,L)[None,:]
        u=(np.exp(2j*np.pi*x*k/L)/np.sqrt(L) if ring else
           np.cos(np.pi*(x+.5)*k/L)*np.sqrt(2/L))
        lam=4*np.sin(np.pi*k[0]/(L if ring else 2*L))**2
        r=np.minimum(k[0],L-k[0]) if ring else k[0]
        w=rng.uniform(1.,2.,13)*rng.choice([-1,1],13)
        d=rng.normal(size=(L,13))+1j*rng.normal(size=(L,13))
        d-=d.mean(axis=0)
        d[:,0]+=L*u[:,0]
        d/=np.linalg.norm(d,2)
        v=-np.cumsum(1j*d*w,axis=0)
        if ring:
            v+=12+5j
            v-=v.mean(axis=0)
        else: v=v[:-1]
        assert np.allclose(grad.T@v,1j*w*d)
        m=u.conj().T@d
        s=np.sum(abs(v)**2)/L**2
        h=np.sum(abs(m)**2/r[:,None]**2)
        assert h/(4*np.pi**2)<=s<=h
        assert abs(s-np.sum(abs(m*w)**2/lam[:,None])/L**2)<1e-11
        for j in range(len(v)):
            dist=abs(np.arange(len(v))-j)
            if ring: dist=np.minimum(dist,L-dist)
            assert np.all(np.sum(abs(v-v[j])**2,axis=1)<=4*dist+1e-10)
        print("ring" if ring else "path",L,"scaled current %.6f, trace/norm %.6f"%(s,L**2*s/np.linalg.norm(v,2)**2))
