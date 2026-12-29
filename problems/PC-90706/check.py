"""Real Gaussian basis check of the beta=1 flag identities. Requires NumPy."""
import numpy as np


def verify(n, delta):
    g = np.random.default_rng(4321+n)
    U = np.linalg.qr(g.normal(size=(n,n))+1j*g.normal(size=(n,n)))[0]
    w, u = U@U.T, U[:, 0]
    x = 1+np.linspace(0.,delta,n)
    p = np.abs(u)**2
    q, tau = x@p, x.mean()
    R = np.abs(w)**2
    r = R@x
    exchange = np.abs(w@(x*u.conj()))**2-R@(x*x*p)
    second = (q*(x+r)+exchange)/n
    raw = np.zeros((5,n))
    def add(A,B):
        eta = A@u-w@B.conj().T@u
        z = np.vdot(u,B@u.conj()).real
        a = (u.conj()*eta).real
        raw[0] += np.abs(eta)**2
        raw[1] += a**2
        raw[2] += a*z
        raw[3] += z*z
        raw[4] += (2*(a+p*z))**2
    Z = np.zeros((n,n),complex)
    add(np.diag(1j*x/np.sqrt(n)),Z)
    for i in range(n):
        for j in range(i,n):
            for phase in [1,1j]:
                E = Z.copy()
                E[i,j] = phase*np.sqrt(x[i]*x[j]/(2*n))
                if j>i:
                    add(E-E.conj().T,Z)
                    E += E.T.copy()
                add(Z,E)
    drift = -2*tau*x*p+raw[0]+4*raw[2]+4*p*raw[3]
    bracket = 2*p*(second-x*x*p/n)+8*p*raw[2]+4*p*p*raw[3]
    assert np.allclose(w@u.conj(),u,rtol=0,atol=1e-13)
    assert abs(sum(drift)) < 1e-12
    assert np.max(abs(raw[0]-second)) < 1e-12
    assert np.max(abs(raw[1]-p/2*(second-x*x*p/n))) < 1e-12
    assert np.max(abs(raw[4]-bracket)) < 1e-12
    assert np.max(abs(exchange)) <= 6*max(p)+2*delta**2+1e-12
    assert raw[3,0] <= 4/n+1e-12
    return 1+2*n*n


if __name__ == "__main__":
    for n in (2,4,7,15):
        dims = [verify(n,d) for d in (0.,0.03,0.35,1.)]
        print("N",n,"real Gaussian directions",dims[0],"x 4 spreads: passed")
