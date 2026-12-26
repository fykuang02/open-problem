"""Finite-dimensional checks of the field and space-time action."""
import numpy as np
from scipy.integrate import quad

K = 1+np.sqrt(13)/2
S = 1.5
m = np.arange(-S, S+1)
P = np.diag(np.sqrt((S-m[:-1])*(S+m[:-1]+1)), -1)
Z = np.diag(m)
I = np.eye(4)
xx = (np.kron(P,P.T)+np.kron(P.T,P))/2
assert abs(np.linalg.eigvalsh(xx)[-1]-K) < 1e-12
print(f"K={K:.9f}, exponent={1/(np.pi*np.sqrt(K)):.9f}")
def at(x,j):
    return np.kron(np.kron(np.eye(4**j),x),np.eye(4**(3-j)))
z = np.array([at(Z,j) for j in range(4)])
p = np.array([at(P,j) for j in range(4)])
H = sum(z[i]@z[i-1] + (p[i]@p[i-1].T + p[i-1]@p[i].T)/2 for i in range(4))
E = np.linalg.eigvalsh(H)[0]
rng = np.random.default_rng(47)
for scale in (0.001,.2,1.,3.):
    h = scale*rng.normal(size=4)
    Hh = H - sum(h[i]*(z[i]+z[i-1]) for i in range(4))
    lhs = np.linalg.eigvalsh(Hh)[0] + h@h/2 - E
    print(f"scale={scale:.3f} shifted energy surplus={lhs:.9f}")
    assert lhs > -1.e-12

def action(L,r):
    k = 2*np.pi*np.arange(1,L)/L
    om = 2*np.sin(k/2)
    coeff = 1-np.exp(-1j*k*r)
    a = 1/np.sqrt(K)
    v = 2*np.sqrt(K)
    J = np.sum(abs(coeff)**2/om)/L
    def profile(s):
        q = a*coeff/om*np.exp(-s*v*om)
        g = np.fft.ifft(np.r_[0,q]).real
        dg = np.fft.ifft(np.r_[0,-v*om*q]).real
        return g, (g+np.roll(g,1))/2, dg
    def costs(t):
        s = np.expm1(t)
        g,f,dg = profile(s)
        d = g - np.roll(g,1)
        df = f - np.roll(f,1)
        exact = dg@dg/8+K*2*np.sum(np.sinh(df/2)**2)
        quadcost = dg@dg/8+K*(d@d)/2
        return 2*(1+s)*np.array([exact,quadcost])
    force = profile(0)[1]
    signal = abs(force[0]-force[r])
    assert abs(signal-a*J)<=2*a
    c = [quad(lambda t:costs(t)[j],0,np.log(1+6*L),epsabs=1e-10)[0] for j in (0,1)]
    assert abs(c[1]-a*a*np.sqrt(K)*J/2)<1e-8
    print(f"L={L:5} r={r:5} I={J:.8f} signal={signal:.8f} action={c[0]:.8f} corrected log={c[0]-signal+np.log(r)/(np.pi*np.sqrt(K)):.8f}")
for L in (16,64,256,1024,4096):
    action(L,L//2)
    action(L,L//4)
