"""Small polynomial projections and an independent harmonic work integration."""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

from functools import lru_cache
from itertools import combinations_with_replacement
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import eigvalsh, solve

# Unit temperature. gamma is the full rate of one flip clock.
gamma, bath = 0.35, 0.92
gap = min(2*gamma, bath)


@lru_cache(None)
def raw(k, quartic):
    if k % 2:
        return 0.
    return quad(lambda x: x**k*np.exp(-x*x/2 - quartic*x**4/4),
                0, np.inf, epsabs=1e-11, epsrel=1e-11)[0]


def moment(k, quartic):
    return raw(k, quartic)/raw(0, quartic)


def galerkin(n, deg, quartic):
    # Coordinates r_1,...,r_n,p_0,...,p_n. H_ij=<mon_i,L mon_j>.
    dim = 2*n+1
    basis = [tuple(t.count(j) for j in range(dim))
             for d in range(deg+1)
             for t in combinations_with_replacement(range(dim), d)]
    index = {a: i for i, a in enumerate(basis)}
    rev = np.array([(-1)**sum(a[n:]) for a in basis])

    @lru_cache(None)
    def gramcol(a):
        return np.array([np.prod([moment(x+y, quartic if j < n else 0)
                          for j, (x, y) in enumerate(zip(a, b))])
                         for b in basis])

    G = np.column_stack([gramcol(a) for a in basis])
    H = np.zeros_like(G)
    for a, col in index.items():
        def add(weight, diff, mult=None, power=1):
            if weight == 0:
                return
            z = list(a)
            z[diff] -= 1
            if mult is not None:
                z[mult] += power
            H[:, col] += weight*gramcol(tuple(z))

        for j in range(n):
            left, right = n+j, n+j+1
            add(a[j], j, right)
            add(-a[j], j, left)
            for power, c in ((1, 1), (3, quartic)):
                add(c*a[left], left, j, power)
                add(-c*a[right], right, j, power)
        H[:, col] -= (bath*a[n]+2*gamma*sum(x % 2 for x in a[n+1:]))*G[:, col]
        if a[n] >= 2:
            z = list(a)
            z[n] -= 2
            H[:, col] += bath*a[n]*(a[n]-1)*gramcol(tuple(z))
    assert np.max(abs(H.T - rev[:, None]*H*rev[None, :])) < 1e-9
    odd = np.ix_(rev < 0, rev < 0)
    assert eigvalsh(-(H+H.T)[odd]/2, G[odd])[0] >= gap-1e-9
    e = np.zeros(len(G))
    e[index[(0,)*(dim-1)+(1,)]] = 1.
    return G, H, e


def chi(G, H, e, freq):
    return e @ G @ solve(1j*freq*G-H, G@e)


def check_bound(n, deg, quartic):
    G, H, e = galerkin(n, deg, quartic)
    e_vpp2 = 1+quartic*(6*moment(2, 1)+9*moment(4, 1))
    row = []
    for freq in (0.2, 1.1, 4., 80.):
        x = chi(G, H, e, freq).real
        den = freq+2*gamma+np.sqrt(2*e_vpp2)/freq
        assert gap/den**2 <= x <= 1/gap
        row.append(x)
    assert abs(row[-1]*80**2 - 2*gamma) < 0.005
    print(f"quartic={quartic} n={n} degree={deg} dim={len(e)} Re chi:",
          " ".join(f"{x:.8f}" for x in row))


def harmonic_work(n):
    # Linear means in physical coordinates with unit driving amplitude.
    G, H, e = galerkin(n, 1, 0)
    freq, end = 1.1, 43.77
    fourier = {1: .5, -1: .5, 2: -.15j, -2: .15j}

    def trajectory(s, y):
        r, p = y[:n], y[n:-1]
        f = np.cos(freq*s)+.3*np.sin(2*freq*s)
        dp = np.diff(np.r_[0., r, 0.]) - 2*gamma*p
        dp[0] += (2*gamma-bath)*p[0]
        dp[-1] += f
        return np.r_[np.diff(p), dp, p[-1]*f]

    ivp = solve_ivp(trajectory, (0, end), np.zeros(2*n+2),
                    rtol=1e-11, atol=1e-13, method="DOP853")
    assert ivp.success
    work = ivp.y[-1, -1]
    # Second solution uses resolvents and the exact transient.
    from scipy.linalg import expm
    L = solve(G, H)
    P = expm(end*L)
    I = np.eye(len(e))
    pred = rate = 0j
    for k, fk in fourier.items():
        u = solve(1j*k*freq*I - L, e)
        rate += abs(fk)**2*(e@G@u)
        for l, fl in fourier.items():
            om = (l+k)*freq
            osc = end if om == 0 else np.expm1(1j*om*end)/(1j*om)
            transient = (I - np.exp(1j*l*freq*end)*P) @ solve(-1j*l*freq*I-L, u)
            pred += fk*fl*(e@G@(osc*u - transient))
    assert abs(pred-work) < 1e-8
    assert abs(rate.imag) < 1e-12
    B = 2/gap + 1/freq
    bound = (2*B/freq + 2*B**2)*sum(map(abs, fourier.values()))**2
    assert abs(work-end*rate) <= bound
    print(f"harmonic n={n}: ODE={work:.8f} resolvents={pred.real:.8f} "
          f"secular={end*rate.real:.8f}")


for length in (1, 2):
    for degree in (3, 5):
        check_bound(length, degree, 1)
check_bound(6, 1, 0)
harmonic_work(6)
