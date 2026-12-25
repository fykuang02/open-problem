"""Independent full-chain Taylor coefficients and ordered signed-tree expansion."""
from itertools import product
from math import sin, pi, sqrt
import numpy as np


def verify(K, seed):
    N, M = 10*K, 10*K + 1
    phase = np.random.default_rng(seed).uniform(0, 2*pi, K)
    x = sqrt(2)*np.cos(phase)
    y = sqrt(2)*np.sin(phase)
    k = np.arange(1, M)
    w = 2*np.sin(pi*k/(2*M))
    C = sqrt(2/M)*np.cos(pi*np.outer(np.arange(M)+.5, k)/M)
    r = [C[:, :K] @ (sqrt(N/K)*x)]
    p = [np.pad(sqrt(N/K)*y, (0,N-K))]
    for h in range(6):
        cube = sum(r[i]*r[j]*r[h-i-j] for i in range(h+1) for j in range(h-i+1))
        r.append(C @ (w*p[h]) / (h+1))
        p.append(-w * (C.T @ (r[h]+cube)) / (h+1))
    hi = k > N//2
    forbidden = max(*(np.linalg.norm(a[hi]) for a in p[:5]),
                    *(np.linalg.norm((C.T @ a)[hi]) for a in r[:6]))
    def lam(j):
        return 4*sin(pi*j/(2*M))**2
    prefactor = sqrt(2*M)*(N/(2*K*M))**3.5
    tree = np.zeros(N)
    count = 0
    domain = list(range(-K,0))+list(range(1,K+1))
    for v in product(domain, repeat=7):
        j = sum(v)
        if j <= N//2:
            continue
        count += 1
        wj = sqrt(lam(j))
        f = (3*wj/40)*lam(sum(v[:3]))*(lam(sum(v[:5]))+2*lam(sum(v[3:6])))
        term = prefactor * f
        for i in v:
            term *= x[abs(i)-1]
        tree[j-1] -= term
    error = np.max(np.abs(tree[hi]-p[5][hi]))
    assert count > 0 and forbidden < 1e-9 and error < 1e-9
    assert np.linalg.norm(p[5][hi]) > 1e-10
    print(f"N={N}, ordered signed terms={count}, forbidden norm < 1e-9, p5 error < 1e-9")
    print(f"  averaged upper harmonic energy / (N*t^10) at scale 1 = {3/22*(1-(2/3)**11)*np.mean(tree**2):.9e}")


if __name__ == "__main__":
    for K in (1, 2, 3):
        verify(K, 127)
    for g in (.01,.1,1.,10.,100.):
        u = 2*g/(1+sqrt(1+3*g))
        assert abs(u+.75*u*u-g)<1e-10
        print(f"g={g:g}, scale^12={u**6:.8g}, log derivative={6*(1+.75*u)/(1+1.5*u):.7f}")
