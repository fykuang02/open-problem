"""Finite dimensional checks of widening, the quasimode step and cutoff counting."""
import numpy as np

rng = np.random.default_rng(12326)
def mat(n, m):
    return rng.normal(size=(n,m)) + 1j*rng.normal(size=(n,m))

n = 23
U = np.linalg.qr(mat(n,n))[0]
e = np.linspace(-1,1,n)
K = (U*e) @ U.conj().T
H = np.linalg.qr(mat(n+8,n+8))[0]
cuts = H[:n,:] * np.linspace(0,1,n)[:,None]
eye = np.eye(n)
norm = np.linalg.norm
for j in range(16):
    eta = 0.025
    R = 1 + j/3
    w = R*eta
    E = e[j]+0.6*w
    def A(t):
        return (U*(1 + ((e-E)/t)**2)**(-0.5)) @ U.conj().T
    P = np.linalg.qr(mat(n,5))[0]
    T = A(w)
    Q = np.linalg.qr(T @ np.linalg.solve(A(eta), P))[0]
    lo = norm((eye-P@P.conj().T)@A(eta),axis=0)
    hi = norm((eye-Q@Q.conj().T)@T,axis=0)
    assert np.all(hi <= R*lo+1e-11)
    assert norm(Q.conj().T@cuts)**2 <= Q.shape[1]+1e-11
    u = U[:,j]+1e-5*U[:,j+1]
    g = np.hypot(1,(e[j]-E)/w)
    residual = norm(K@u-e[j]*u)/w
    assert norm(np.linalg.solve(T,u)-g*u) <= residual+1e-11
    B = np.argsort(abs(u))[-4:]
    assert norm(u[B]) <= g*(norm(hi[B])*norm(u)+norm(Q.conj().T@u))+residual+1e-11
for p in np.logspace(-6,4,100):
    a = min(1/24,p/16)
    d = a/101
    assert p*(.5-a/4)/2 > a+d and -.5+a+4*d/3 < -1/3
print("16 complex projection and cutoff tests, 100 moment exponent checks passed")
