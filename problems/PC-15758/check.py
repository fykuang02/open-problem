import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

r = .4
w = 1-2*r
F = np.array([.7, 1.])
# In the compact tip window below the initial disk is behind the outgoing
# arc. Only rows zero and one can meet it. Test all candidate centers.
n = 66
step = w*1.28/n
sa, sz = np.meshgrid(step*(np.arange(n)+.5), step*(np.arange(n)+.61))
for s in [12., 36., 108., 324.]:
    V = s*s
    a, z = sa.ravel()/s, sz.ravel()/s
    u = np.column_stack((np.sqrt(1-a*a),a))
    perp = np.column_stack((-a,u[:,0]))
    q = (r-z)[:,None]*perp + np.sqrt(z*(2*r-z))[:,None]*u
    acc = F/V**2
    live = np.ones(len(a), dtype=bool)
    for i in range(int(s)+2):
        for j in (0,1):
            if i == j == 0:
                continue
            b = q-np.array([i,j])
            t = np.clip(-(b*u).sum(axis=1),0,s)
            for _ in range(3):
                v = u+t[:,None]*acc
                pos = b+t[:,None]*(u+.5*t[:,None]*acc)
                d2 = (v*v+pos*acc).sum(axis=1)
                assert d2.min()>.9
                t = np.clip(t-(pos*v).sum(axis=1)/d2,0,s)
            pos = b+t[:,None]*(u+.5*t[:,None]*acc)
            live &= (pos*pos).sum(axis=1)>r*r
    scaled = step**2*np.sum(live/u[:,0])/(4*np.pi*r)
    ratio = scaled/(w*w/(8*np.pi*r))
    print("s=%3d V=%6d tip window / prediction %.5f" % (s,V,ratio))
assert abs(ratio-1)<.04
