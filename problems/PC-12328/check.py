"""Test the Schur window against the full eigensystem, including close poles."""
import numpy as np

rng = np.random.default_rng(3450)
n, b = 72, 8
c = (rng.normal(size=(n-1, n-1)) + 1j*rng.normal(size=(n-1, n-1))) / np.sqrt(2*n)
k = (c+c.T.conj())/np.sqrt(2)
k[:b-1, :b-1] = np.diag(np.linspace(0.2, 0.85, b-1))
d, U = np.linalg.eigh(k)
v = rng.normal(size=n-1) + 1j*rng.normal(size=n-1)
v[:b-1] = 0
v /= np.linalg.norm(v)
weight = abs(U.T.conj()@v)**2
for eta in [0.03, 0.003, 0.0003]:
    energies = np.r_[np.linspace(-0.7, 0.1, 61), d[abs(d)<0.1]]
    seen, least = 0, 1.
    for e in energies:
        a = np.zeros((n,n),complex)
        a[0,0], a[1:,1:] = e, k
        a[1:,0], a[0,1:] = np.sqrt(eta)*v, np.sqrt(eta)*v.conj()
        z = e + 1j*eta
        lam, Q = np.linalg.eigh(a)
        g = np.sum(weight/(d-z))
        mass = abs(Q[0,:])**2
        smoothed = (eta*np.sum(mass/(lam-z))).imag
        assert abs(smoothed - (-1/(1j+g)).imag) < 1e-9
        if abs(g)>2:
            continue
        seen += 1
        prob = mass[abs(lam-e)<=6*eta].sum()
        least = min(least,prob)
        assert smoothed >= 1/9-1e-10 and prob >= 1/18-1e-10
        assert (abs(lam-e)<=6*eta).sum() <= 1+(abs(d-e)<=6*eta).sum()
    assert seen
    print(f"eta={eta:g}, passing Schur cutoff={seen}/{len(energies)}, min mass={least:.6f}")
