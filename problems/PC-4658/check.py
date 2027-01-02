"""Finite point clouds test the geometric comparison, without estimating jamming."""
import numpy as np
from math import pi
rng=np.random.default_rng(4658)
def trial(d):
    points=rng.normal(size=(550,d))
    j=np.argmin(np.sum(points**2,axis=1))
    p0=points[j]
    h=points-p0
    active=[j]
    ys=[-p0]
    for i in range(d):
        y=ys[-1]
        v=y.copy()
        if i:
            Q,_=np.linalg.qr(h[active[1:]].T)
            v-=Q@(Q.T@y)
        gap=np.sum(h*h,axis=1)-2*h@y
        denom=2*h@v
        gap[active]=np.inf
        ids=np.flatnonzero(denom>1e-10)
        lengths=gap[ids]/denom[ids]
        k=lengths.argmin()
        assert 0<lengths[k]<np.inf
        active.append(ids[k])
        ys.append(y+lengths[k]*v)
    Y=np.array(ys)
    gram=Y@Y.T
    times=np.diag(gram)
    assert (np.diff(times)>0).all()
    assert (gram>=np.minimum.outer(times,times)-1e-9).all()
    if d==2:
        phi=np.arange(8192)*2*pi/8192
        dots=Y@np.stack([np.cos(phi),np.sin(phi)])
        ratio=np.maximum(dots.max(axis=0),0)@np.maximum(dots.max(axis=0),0)/(len(phi)*times[-1]/4)
        assert 1-1e-7<=ratio<=2+1e-7
        return ratio
for d in (2,3,5,8):
    ratios=[trial(d) for i in range(40)]
    print('d, tested paths',d,len(ratios))
    if d==2:print('planar min and max volume ratio',round(min(ratios),6),round(max(ratios),6))
