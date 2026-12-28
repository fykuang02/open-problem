"""Deterministic checks of the dressing, covariance, and two asymptotic regimes."""
from math import cosh, sinh, tanh, sqrt, exp, erfc, pi, fsum


def modes(h, eta=0., fermi=True, scale=1.):
    m = tanh(h)
    out = []
    for s in range(1, int(40/h)+2):
        r = (sinh(h)/sinh((s+1)*h))**2
        g = m/tanh((s+1)*h)/(1-r)
        H = ((s+1)/tanh((s+1)*h)-1/m)/(1-r)
        w = r*(1-r) if fermi else r
        v = scale*exp(-eta*(s-1))/(s*s)
        out.append((s, r, g, H, w, v))
    return out


def diffusion(h, rows):
    return 2*fsum(H**2*w*v for s, r, g, H, w, v in rows)/tanh(h)**2


def psi(a, sd):
    x = a/sd
    if x >= 38:
        return 0.
    return sd*(sqrt(2/pi)*exp(-x*x/2)-x*erfc(x/sqrt(2)))


def cov(rows, sd, lag):
    return fsum(H*H*w*g*psi(v*lag/g, sd) for s, r, g, H, w, v in rows)


h = .55
m = tanh(h)
rows = modes(h)
idx = range(len(rows))
M = [[2*(min(i, j)+1)-int(i == j) for j in idx] for i in idx]
L = [[2*rows[min(i, j)][3]*rows[max(i, j)][2]/m
      - int(i == j)/(1-rows[i][1]) for j in idx] for i in idx]
err = 0.
for i in idx:
    for j in idx:
        est = L[i][j]+fsum(M[i][k]*rows[k][1]*L[k][j] for k in idx)
        err = max(err, abs(est-M[i][j]))
    for column, rhs in [(2, 1), (3, i+1)]:
        est = rows[i][column]+fsum(M[i][k]*rows[k][1]*rows[k][column] for k in idx)
        err = max(err, abs(est-rhs))
assert err < 1.e-11
assert abs(4*fsum(H**2*w*g for s, r, g, H, w, v in rows)-(1-m*m)) < 1.e-13
print("Dressing residual below 1e-11. Fermi susceptibility identity passed.")

# Construct each random-interval Gram form by splitting at all endpoints.
times = [-1.1, 0., .4, 1.8, 4.]
a = [2., -3., 1., 4., -2.]
for Z in [-.65, 1.3]:
    exact, gram = 0., 0.
    for s, r, g, H, w, v in rows:
        for sign in [-1, 1]:
            intervals = [sorted((.1*s-sign*v*t, .1*s+g*Z-sign*v*t)) for t in times]
            cuts = sorted(set(x for pair in intervals for x in pair))
            for x, y in zip(cuts, cuts[1:]):
                total = sum(b for b, (l, u) in zip(a, intervals) if l <= x and u >= y)
                gram += .5*w*H**2*(y-x)*total**2
        exact += H**2*w*fsum(a[i]*a[j]*max(0., g*abs(Z)-v*abs(x-y))
                              for i, x in enumerate(times) for j, y in enumerate(times))
    assert abs(gram-exact) < 1.e-12
print("Five-time interval covariance passed for both wall signs.")


def simpson(func, upper=32., n=32000):
    return fsum(func(i*upper/n)*(1 if i in (0, n) else (2 if i%2 == 0 else 4))
                for i in range(n+1))*upper/(3*n)


def weight(x):
    return ((x/tanh(x)-1)/sinh(x))**2 if x else 0.


C2 = simpson(lambda x: weight(x)/x**2 if x else 1/9)
assert abs(C2-.153841979601) < 1.e-10
limit = simpson(lambda x: weight(x)/tanh(x)*psi(tanh(x)/x**2, sqrt(4*C2)) if x else 0.)
print("Isotropic iterated limit at scaled lag 1, Fermi gas")
print("     h         hD      sqrt(h) K(h^(-3/2))")
for h in [.1, .03, .01, .003, .001]:
    rows = modes(h)
    D = diffusion(h, rows)
    observed = sqrt(h)*cov(rows, sqrt(2*D), h**-1.5)
    print("%7.3f   %.8f   %.8f" % (h, h*D, observed))
print("  limit   %.8f   %.8f" % (2*C2, limit))
assert abs(observed-limit) < .005

# Test the periodic coefficient at a prescribed offset in species index.
h, eta = .7, 2.
rows = modes(h, eta)
sd = sqrt(2*diffusion(h, rows))
print("Easy-axis lag, h=0.7 eta=2, normalized covariance")
for offset in [.1, .6]:
    limit = fsum(exp(-2*h*(j-offset))*psi(exp(-eta*(j-offset)), sd)
                 for j in range(-15, 50))
    # Extend the truncation only for these extremely long lags.
    rows_long = list(rows)
    m = tanh(h)
    for s in range(len(rows)+1, 335):
        r = (sinh(h)/sinh((s+1)*h))**2
        g = m/tanh((s+1)*h)/(1-r)
        H = ((s+1)/tanh((s+1)*h)-1/m)/(1-r)
        rows_long.append((s, r, g, H, r*(1-r), exp(-eta*(s-1))/s**2))
    vals = []
    for i in [16, 64, 256]:
        R = i+offset
        lag = m*R**2*exp(eta*(R-1))
        vals.append(cov(rows_long, sd, lag)/(4*sinh(h)**2*m*R**2*exp(-2*h*(R+1))))
    print("offset %.1f   %.7f %.7f %.7f    limit %.7f" % (offset, *vals, limit))
    assert abs(vals[-1]/limit-1) < .02
