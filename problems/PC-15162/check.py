"""Static quantum transfer test, then an independent linear stochastic comparison."""
import numpy as np
from scipy.optimize import brentq
from math import comb, sqrt, pi

def static(eps, p):
    pi0 = np.array([1-p, p])
    mat = (1-eps)*np.eye(2)+eps*np.tile(pi0, (2, 1))
    r = np.sqrt(mat)
    rho = r.T @ np.diag(pi0) @ r
    A = [np.outer(np.eye(2)[i], r[i]) for i in range(2)]
    I = np.eye(2)
    X = np.array([[0., 1.], [1., 0.]])
    Z = np.diag([-1., 1.])
    q = (np.kron(Z,I)+np.kron(I,Z)+np.kron(X,X))/2
    def insert(O, R):
        ops = [I]
        for _ in range(round(np.log2(len(O)))):
            ops = [a @ b for a in ops for b in A]
        w = np.array(ops)
        return np.einsum("ji,iab,bc,jdc->ad", O, w, R, w)
    def avg(B):
        return np.trace(rho @ B)
    assert np.linalg.norm(insert(I,I)-I) < 1e-12
    mu = avg(insert(q, I))
    v0 = avg(insert(q @ q, I))-mu**2
    v1 = avg(insert(np.kron(q,I) @ np.kron(I,q), I))-mu**2
    R = insert(q,I)
    c = []
    for _ in range(7):
        c.append(avg(insert(q,R))-mu**2)
        R = insert(I,R)
    assert np.allclose(np.array(c[2:]), (1-eps)*np.array(c[1:-1]), atol=2e-13,rtol=0)
    chi = v0+2*(v1+c[0]+c[1]/eps)
    return mu, chi

print("Fixed mean zero, local density (ZI+IZ+XX)/2")
print(" eps           p       eps*chi")
for eps in [0.25, 0.1, 0.03, 0.01, 0.001]:
    p = brentq(lambda u: static(eps,u)[0], 0.1, 0.9)
    m, s = static(eps, p)
    assert abs(m) < 1e-10
    print(f"{eps:6.3f}   {p:10.7f}   {eps*s:10.7f}")
assert abs(eps*s-2) < 0.01

# This is an illustrative two-mode stochastic update, not a Hamiltonian quench.
def comparison(T, s=5., c=1.):
    # Fourier-space covariance iteration from the local update.
    L = 4*T+8
    theta = 2*pi*np.arange(L)/L
    d = np.exp(-1j*theta)
    k = (1+d)/2
    noise = c/8*abs(d-1)**2
    self_cov = np.full(L, s/4)
    pair_cov = np.full(L, s/4, dtype=complex)
    for _ in range(T):
        self_cov = abs(k)**2*self_cov+noise
        pair_cov = k*k*pair_cov
    spatial = np.fft.ifft(2*self_cov+2*pair_cov.real).real
    assert abs(spatial.sum()-s) < 1e-10
    length = 2*T+2
    slope = (length*(spatial[0]-s)+2*np.dot(np.arange(length-1,0,-1),spatial[1:length]))/T
    dev = T*comb(2*T,T)/4**T
    assert abs(slope+s/2+(s/2-c)*dev/T) < 1e-9
    return slope, c-s, slope-(c-s)

print("Stochastic comparison with s=5 and c=1")
print("time      actual   interface   gap")
for t in (4, 16, 64, 256, 1024):
    vl, vr, gap = comparison(t)
    print(f"{t:4d}  {vl:10.6f} {vr:10.6f}  {gap:9.6f}")
assert abs(gap-1.5) < 0.03
