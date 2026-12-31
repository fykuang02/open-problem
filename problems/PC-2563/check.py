"""Check return integral, harmonic inversion, and annular sharpness."""
from math import cos, erf, exp, fsum, isclose, log, pi, sin, sqrt


def integrate(f, a, b, n=8192):
    d = (b-a)/n
    return d/3 * fsum((1 if i in (0, n) else 2 if i%2 == 0 else 4)*f(a+i*d)
                      for i in range(n+1))


def angular(theta):
    # r=tan(theta). Include the Jacobian by cancelling C.
    s, c = sin(theta), cos(theta)
    q = s**4 - (s*c)**2 + c**4
    return 6*(s*c)**4*(1/(4*q*q)+1/(8*q))


k = integrate(angular, 0, pi/2)/pi
assert isclose(k, 37/192, rel_tol=1e-12)
print(f"McKean integral / pi = {k:.12f}")


def harmonic(omega, drive, gamma, temp, threshold):
    # U=omega^2*s/2. Component position variance is S.
    S = temp/(omega**2-drive**2)
    far = exp(-threshold/(2*S))
    fluxes = [-drive*p/(2*pi) for p in (1-far, far)]
    rate = omega/pi
    slope = k*gamma*temp/(2*pi*S*omega)
    d = -2*pi*sum(fluxes)
    var = -threshold/(2*log(fluxes[1]/sum(fluxes)))
    t = var*((pi*rate)**2-d*d)
    g = slope*(2*pi*var*pi*rate)/(k*t)
    assert all(isclose(x, y, rel_tol=1e-11) for x, y in
               [(drive, d), (temp, t), (S, var), (gamma, g)])
    print(f"Recovered drive={d:.5g} T={t:.5g} friction={g:.5g}")


harmonic(1.9, -1.71, 2.6, 1.3, 2.3)
harmonic(4.8, 0.65, 0.52, 1.24, 0.08)


def G(q):
    return exp(-q*q/2)/(sqrt(2*pi)*q)


def B(q):
    return 2*G(q)+erf(q/sqrt(2))


def find_q(k0):
    lo, hi = 0.0001, 6
    assert B(lo) > k0 > B(hi)
    for _ in range(80):
        mid = (lo+hi)/2
        if B(mid) > k0:
            lo = mid
        else:
            hi = mid
    return mid


previous = 0.0
for M in (1, 4, 16, 64, 256):
    def average(fun):
        return integrate(lambda q: exp(-M*(q*q-1)**2)*fun(q), 0, 3)

    norm = average(lambda q: q)
    eg = average(lambda q: exp(-q*q/2)/sqrt(2*pi))/norm
    K = 2*eg + average(lambda q: q*erf(q/sqrt(2)))/norm
    ex = average(lambda q: q**3)/norm
    q = find_q(K)
    assert ex > q*q and eg < G(q)
    ratio = q*q*eg/(G(q)*ex)
    assert previous < ratio < 1
    previous = ratio
    print(f"Quartic M={M:<3} bound / rate = {ratio:.8f}")
assert previous > 0.99
