"""Finite checks for the deterministic occupation lemma. Python 3 + NumPy."""
import numpy as np

# A centered width-T Gaussian dominates the normalized window density
# after multiplication by sqrt(2 pi) exp(1/8). For bins j steps away,
# distance is at least max(0,j-1)/T.
C = np.sqrt(2*np.pi)*np.exp(1/8)*(3+2*np.exp(-.5)/(1-np.exp(-1.5)))
print("Schur constant upper bound %.8f" % C)

def test(E, w, T, k, offset):
    labels = np.floor(E*T+offset)
    _, idx = np.unique(labels, return_inverse=True)
    bins = np.bincount(idx.ravel(), weights=w)
    S = np.sort(bins)[-k:].sum()
    K = np.sqrt(w[:, None]*w) * np.sinc(T*(E[:, None]-E)/(2*np.pi))
    lam = np.linalg.eigvalsh(K)
    best = lam[-k:].sum()
    assert np.cos(.25)**2*S <= best+1e-11
    assert best <= 2*(1+C)*S+1e-11
    assert best <= C*k*bins.max()+1e-11
    print("T=%7.2f k=%d S=%.8f best=%.8f" % (T, k, S, best))
    return best

rng = np.random.default_rng(9719720)
n = 13
a = np.eye(n, k=1)+np.eye(n, k=-1)
H = np.kron(a, np.eye(n))+np.kron(np.eye(n), a)
H += np.diag(.32*rng.normal(size=n*n))
E, U = np.linalg.eigh(H)
w = U[n*n//2, :]**2
w *= (.4 < abs(E)) & (abs(E) < 3.6)
print("finite open box, retained mass %.8f" % w.sum())
for T in (1., 19., 177., 1200.):
    test(E, w, T, 4, .37)
# The spectral weights at these 120 frequencies are equal. Every
# sliding window of length one gives exactly orthogonal exponentials.
j = np.arange(120)
for k in (1, 4, 12):
    b = test(2*np.pi*j, np.ones(len(j))/len(j), 1., k, .2)
    assert abs(b-k/len(j)) < 1e-12
