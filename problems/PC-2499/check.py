"""Conditional class-C spin projection and a finite-network check."""
import os
for key in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import norm as spnorm, eigs
from scipy.integrate import quad

rng = np.random.default_rng(2499)


def disk(z2, c1, scale, u=.5):
    # q1=scale*(c1+sqrt(1-|c1|^2)*Z), q2=z2.
    sigma2 = scale**2*np.maximum(0, 1-abs(c1)**2)
    d2 = abs(scale*c1-z2/u)**2
    r2 = (u**-2-1)*abs(z2)**2
    a = sigma2+d2-r2
    return .5*(1-a/np.sqrt(a*a+4*sigma2*r2))


def evolution(L):
    cells = [(x, y) for x in range(L) for y in range(L)]
    rows = [[p for p in cells if sum(p) % 2 == parity] for parity in (0, 1)]
    maps = []
    for parity in (0, 1):
        index = {p: i for i, p in enumerate(rows[1-parity])}
        size = 2*L*L
        rr, cc, vals = [], [], []
        coeffs = rng.normal(size=(len(index), 2, 4))
        coeffs /= np.linalg.norm(coeffs, axis=2, keepdims=True)
        for i, site in enumerate(rows[parity]):
            for m, step in enumerate((1, -1)):
                end = list(site)
                end[parity] = (end[parity]+step) % L
                j = index[tuple(end)]
                a, b, c, d = coeffs[i, m]
                U = np.array([[a+1j*b, c+1j*d], [-c+1j*d, a-1j*b]])
                for out in (0, 1):
                    val = -1 if m == out == 1 else 1
                    for s in (0, 1):
                        for t in (0, 1):
                            rr.append(4*j+2*out+s)
                            cc.append(4*i+2*m+t)
                            vals.append(val*U[s, t]/np.sqrt(2))
        maps.append(coo_matrix((vals, (rr, cc)), shape=(size, size)).tocsc())
    # Return map to the even nodes. Its small phases are twice the one-step phases.
    return maps[1]@maps[0], rows[0]


def run(L, samples):
    results = []
    for sample in range(samples):
        M, loc = evolution(L)
        if not sample:
            assert spnorm(M@M.conj().T-eye(M.shape[0])) < 1.e-10
        v0 = rng.normal(size=M.shape[0])+1j*rng.normal(size=M.shape[0])
        lam, vec = eigs(M, k=6, sigma=1., v0=v0, tol=1.e-11)
        assert np.linalg.norm(M@vec-vec*lam) < 1.e-8
        ph = np.angle(lam)/2
        ix = np.where(ph > 1.e-10)[0]
        i, j = ix[np.argsort(ph[ix])[:2]]
        assert abs(ph[i]-ph[j]) > 1.e-10
        scale = L**1.75
        if ph[j]*scale > 12:
            continue
        gap = (ph[j]-ph[i])*scale
        # Retain the positively directed outgoing channel of each even node.
        a = vec[:, i].reshape(-1, 4)[:, :2]
        b = vec[:, j].reshape(-1, 4)[:, :2]
        alpha = np.linalg.norm(a, axis=1)
        beta = np.linalg.norm(b, axis=1)
        c = np.sum(a.conj()*b, axis=1)/(alpha*beta)
        s = beta/alpha
        idx = {p: k for k, p in enumerate(loc)}
        for r in sorted(set([2, L//2, max(2, L//4)])):
            k = [idx[(x+r) % L, y] for x, y in loc]
            R = b[:, 0]*a[k, 0]/(a[:, 0]*b[k, 0])
            X = 2*R.real/(1+abs(R)**2)
            ratio = s/s[k]
            # Integrate over the second projection with fresh independent samples.
            z = rng.normal(size=(len(k), 128, 4))
            Z = (z[:, :, 0]+1j*z[:, :, 1])/(z[:, :, 2]+1j*z[:, :, 3])
            q2 = c[k, None]+np.sqrt(np.maximum(0, 1-abs(c[k, None])**2))*Z
            pred = disk(q2, c[:, None], ratio[:, None]).mean()
            den = (alpha*beta[k])**2+(beta*alpha[k])**2
            num = 2*alpha*beta*alpha[k]*beta[k]*np.real(c*c[k].conj())
            neg = disk(q2, -c[:, None], ratio[:, None]).mean()
            results.append([r, gap, np.mean(X > .5), pred,
                            np.mean(abs(np.log(ratio))), np.mean(X), neg,
                            np.mean(X*X), num.mean(), den.mean()])
    return np.array(results)


def tail_test():
    # Orthogonal spinors. Integrate the second radial squared modulus in log coordinates.
    for s in (1.e-2, 1.e-4, 1.e-6, 1.e-8):
        def f(v):
            z = np.exp(v*.5)
            # Rationalized disk formula for positive a.
            a = s*s+z*z
            delta = np.sqrt(a*a+12*s*s*z*z)
            return z*z/(1+z*z)**2 * 6*s*s*z*z/(delta*(delta+a))
        v = quad(f, -95., 55., epsabs=1.e-25, epsrel=1.e-10, points=[2*np.log(s), 0])[0]
        coeff = v/(s*s*np.log(1/s))
        print(f"s={s:.0e} P/(s^2 log(1/s))={coeff:.6f}")
    assert 5.4 < coeff < 6.1


if __name__ == "__main__":
    tail_test()
    print("L r gap-bin n Pdirect Pkernel SEkernel mean|log S| mean X Pneg rmsX ratio-of-means")
    for L, reps in ((4, 384), (8, 320), (16, 192), (32, 96)):
        rows = run(L, reps)
        for r in sorted(set(rows[:, 0])):
            sub = rows[rows[:, 0] == r]
            for label, a in (("all", sub), ("<1", sub[sub[:, 1] < 1]), (">=1", sub[sub[:, 1] >= 1])):
                if len(a) < 2:
                    continue
                mean = a.mean(axis=0)
                se = a[:, 3].std(ddof=1)/np.sqrt(len(a))
                print(f"{L:2} {int(r)} {label:>4} {len(a):3} {mean[2]:.5f} {mean[3]:.5f}",
                      f"{se:.5f} {mean[4]:.5f} {mean[5]:+.5f} {mean[6]:.5f}",
                      f"{np.sqrt(mean[7]):.5f} {mean[8]/mean[9]:+.5f}")
                if label == "all":
                    diff = a[:, 2]-a[:, 3]
                    assert abs(diff.mean()) <= 5*diff.std(ddof=1)/np.sqrt(len(a))
