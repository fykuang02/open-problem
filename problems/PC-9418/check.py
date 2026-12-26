"""Thermodynamic finite differences and finite-ring checks of the cubic defect."""
from itertools import product
import numpy as np
from scipy.special import gammaln, digamma, polygamma
from scipy.integrate import quad


def state(x, s):
    t = np.exp(2*(s-gammaln(x)+x*digamma(x)-x))
    return np.array([-np.log(t)-digamma(x), x*t-1])


def analytical(x, T):
    p = polygamma(1, x)
    q = polygamma(2, x)
    h, hp = 2*(x*p-1), 2*(p+x*q)
    d = h+p
    c2 = T*(1+x*h)/d
    slope = h+(h+x*hp)/(1+x*h)-(hp+q)/d
    G = np.sqrt(T/2)*slope/(4*d)
    return c2, G, h/d


for x, T in [(0.2, 1.4), (1., 1.), (5., .8)]:
    c2, G, Pe = analytical(x, T)
    s = .5*np.log(T)+gammaln(x)-x*digamma(x)+x
    step = 1e-4*x
    vals = [state(x+k*step, s) for k in (-1, 0, 1)]
    d1 = (vals[2]-vals[0])/(2*step)
    d2 = (vals[2]+vals[0]-2*vals[1])/step**2
    c2num = -d1[1]/d1[0]
    Gnum = -np.sqrt(T/2)*(d2[1]/d1[1]-d2[0]/d1[0])/(4*d1[0])
    assert np.isclose(c2, c2num, rtol=1e-6)
    assert np.isclose(G, Gnum, rtol=2e-5)
    assert G > np.sqrt(T/2)*Pe/8
    print("x %.1f  T %.1f  c^2 %.6f  G %.6f" % (x, T, c2, G))

# Enumerate independent stretches on a four-bond ring for the determinant identity.
# These test probabilities are arbitrary, not Gibbs weights.
ygrid = np.array([.3, 1.2, 2.8])
w = np.array([.25, .4, .35])
p = np.array([.1, -.2, 1.3, -.5])
g = .12
for label in ["quadratic", "tangent"]:
    if label == "quadratic":
        z = ygrid + g*ygrid**2
        f = ygrid + 2*g*ygrid**2 - 1
        basis = np.array([ygrid, ygrid**2])
        exponent = 2
    else:
        z = ygrid + g*ygrid*np.log(ygrid)
        f = z + g*ygrid - 1
        basis = np.array([ygrid, ygrid*np.log(ygrid)])
        exponent = 4
    acc = 0.
    for seq in product(range(3), repeat=4):
        a = z[list(seq)]
        b = f[list(seq)]
        dp = np.roll(b, 1)-b
        dz = -(b+1)*(np.roll(p, -1)-p)
        derivative = p**2 @ dp + (p + np.roll(p, -1)) @ dz + (dp+np.roll(dp, -1)) @ a
        assert abs(derivative - (np.roll(b, 1) @ a - np.roll(a, 1) @ b)) < 1.e-12
        acc += np.prod(w[list(seq)])*derivative**2 / 4
    cov = np.cov(basis, aweights=w, ddof=0)
    assert abs(acc-2*g**exponent*np.linalg.det(cov)) < 1.e-13
    print(label, "defect variance per site %.10f" % acc)

    # Gibbs overlap at T = 1 and P = 0 (shape 1).
    def zf(y):
        if label == "quadratic":
            return y + g*y*y, y+2*g*y*y-1
        return y+g*y*np.log(y), y+g*y*(np.log(y)+1)-1

    def integrate(func):
        return quad(lambda y: func(*zf(y))*np.exp(-zf(y)[0]), 0., np.inf,
                    epsabs=1e-11, epsrel=1e-11)[0]

    norm = integrate(lambda z, f: 1.)
    assert abs(integrate(lambda z, f: f)/norm) < 1e-9
    assert abs(integrate(lambda z, f: z*f)/norm-1) < 1e-9
print("PASS")
