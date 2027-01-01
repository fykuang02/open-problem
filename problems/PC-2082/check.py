"""Exact window kernels for discrete spectral measures and a moving tube count."""
import numpy as np
rng = np.random.default_rng(2082)
x = np.sort(rng.normal(size=82))
p = rng.exponential(size=x.size)
p /= p.sum()
d = x[:,None]-x[None,:]
const = 2*np.exp(0.25)*np.sqrt(np.pi)*sum(np.exp(-np.arange(40)**2/4))
for T in [2, 5, 17, 80, 320]:
    m = max(p[(x>=a)&(x<=a+1/T)].sum() for a in x)
    for s in [-3.4, 0, 100]:
        F = np.outer(np.sqrt(p),np.sqrt(p))*np.exp(-1j*(s+T/2)*d)
        B = F*np.sinc(T*d/(2*np.pi))
        G = np.exp(.25)*np.sqrt(np.pi)*F*np.exp(-(T*d)**2/4)
        assert np.linalg.eigvalsh(G-B)[0] > -1e-12
        lam = np.linalg.eigvalsh(B)[::-1]
        assert abs(lam.sum()-1)<1e-10
        assert np.all(lam.cumsum()<=const*m*np.arange(1,1+len(p))+1e-10)
for r in range(1,16):
    path = rng.choice([-1,1],(40,2)).cumsum(0)
    length = np.linalg.norm(np.diff(path,axis=0),axis=1).sum()
    disk = [(x,y) for x in range(-r,r+1) for y in range(-r,r+1) if x*x+y*y<=r*r]
    sites = {(a+x,b+y) for a,b in path for x,y in disk}
    assert len(sites) <= (1+int(length/r))*(4*r+1)**2
print("15 exact time-window kernel comparisons and 15 tube counts passed")
