"""Synthetic moment and sample-design checks only. No experimental records."""
import cmath
from math import exp, log, log1p, pi, sin, sqrt, ceil
from random import Random


def source(n, t, u):
    # a=sqrt(t)*a0+sqrt(1-t)*d, c=sqrt(1-t)*a0-sqrt(t)*d
    return (t*n+(1-t)*u, n, (1-t)*n+t*u,
            sqrt(t*n*(n+1)), sqrt(t*(1-t))*(n-u), sqrt((1-t)*n*(n+1)))


def margin(data, r):
    a, b, c, m, k, s = data
    return (abs(m)**2 - a*b - 2*r*abs(m.conjugate()*k-a*s.conjugate())
            - r*r*(a*(1+c)-abs(k)**2))


def direct(data, w):
    a, b, c, m, k, s = data
    scale = sqrt(1-abs(w)**2)
    bw = (b+2*(w*s.conjugate()).real+abs(w)**2*(1+c))/scale**2
    mw = (m+w*k)/scale
    return (abs(mw)**2-a*bw)*scale**2


def critical_u(n, t, r):
    return (t*n*(1-r*r) /
            ((1-t)*n+2*r*sqrt((1-t)*n*(n+1))+r*r*(n+1-t)))


def worst_choice(phase,r):
    return -r*phase.conjugate()/abs(phase) if phase else r


def disk_test():
    rng = Random(14419)
    max_error = 0.0
    for _ in range(250):
        n, t, u, r = (0.01+3*rng.random(), 0.01+0.98*rng.random(),
                      3*rng.random(), 0.98*rng.random())
        a, b, c, m, k, s = source(n, t, u)
        # Independent rephasings of the three packets.
        x, y, z = [cmath.exp(2j*pi*rng.random()) for _ in range(3)]
        data = (a, b, c, m*x*y, k*x*z.conjugate(), s*z*y)
        f = margin(data, r)
        assert (f > 0) == (u < critical_u(n, t, r))
        phase = data[3].conjugate()*data[4]-a*data[5].conjugate()
        w = worst_choice(phase,r)
        max_error = max(max_error, abs(direct(data, w)-f))
        for j in range(512):
            w = r*cmath.exp(2j*pi*j/512)
            assert direct(data, w) >= f-1e-11
            assert direct(data,w)/(1-abs(w)**2) >= f/(1-r*r)-1e-10
        for _ in range(64):
            w = r*rng.random()*cmath.exp(2j*pi*rng.random())
            assert direct(data, w) >= f-1e-11
            assert direct(data,w)/(1-abs(w)**2) >= f/(1-r*r)-1e-10
    assert max_error < 1e-11
    print("250 rephased trials, direct disk error < 1e-11 and all sampled points passed")


def sinc(x):
    return sin(pi*x)/(pi*x) if x else 1.0


def overlap(x):
    return abs(sinc(x)+2/3*(sinc(x+1)+sinc(x-1))+
               (sinc(x+2)+sinc(x-2))/6)


def tail_log(eps, sign):
    # log of Chernoff base for one whitened complex dimension-three record
    theta = sign*eps/4
    return log1p(((1-theta)**(-3)-1)/3)-theta*(1+sign*eps)


def pad(data, rho, eta, noise, eps):
    a, b, c, m, k, s = data
    lam = 2*eps/(1+eps)
    q = noise/(eta*(1-rho*rho)**2)
    return (a+lam*(1+noise)/eta, b+lam*(1/eta+q*(1+rho*rho)),
            c+lam*((1-eta)/eta+q*(1+rho*rho)), m, k, s-2*lam*q*rho)


def run():
    disk_test()
    print("t u rescaled normalized")
    for t0,u0 in ((0.6,0.60),(0.6,0.25),(1.,0.)):
        data0=source(.2,t0,u0)
        F=margin(data0,.25)
        print(t0,u0,format(F,'.6f'),format(F/(1-.25**2),'.6f'))
    pure=source(.2,1.,0.)
    phase=pure[3].conjugate()*pure[4]-pure[0]*pure[5].conjugate()
    assert phase==0
    for r0 in (0,.25,.6,.9,.99):
        assert worst_choice(phase,r0)==r0
        for w in (r0,1j*r0,-r0,0):
            assert abs(direct(pure,w)/(1-abs(w)**2)-.2)<1e-12
    print("zero interference control passed")
    n, t, u, r = 0.2, 0.6, 0.25, 0.25
    data = source(n, t, u)
    print("n,t,u,r", n, t, u, r)
    print("a,b,c populations and m,k,s", *(f"{x:.8f}" for x in data))
    print("critical u and rescaled F_r", f"{critical_u(n,t,r):.8f}", f"{margin(data,r):.8f}")
    for j in (1, 2, 3):
        N = 4096
        xs = [(i+0.5)/N-0.5 for i in range(N)]
        weights = [sin(pi*(x+0.5))**4 for x in xs]
        num = abs(sum(p*cmath.exp(2j*pi*j*x) for p, x in zip(weights, xs)))
        assert abs(num/sum(weights)-overlap(j)) < 1e-12
    print("Hann overlaps at one, two and three bins",
          *(f"{overlap(j):.8f}" for j in (1, 2, 3)))
    eta, noise = 0.50, 0.05
    print("eta,electronic variance", eta, noise)
    print("eps M_for_each_tail_le_0.01 lower_tail upper_tail F_1bin F_2bin F_3bin")
    for eps in (0.025, 0.020, 0.015, 0.010, 0.005):
        logs = [tail_log(eps, sign) for sign in (-1, 1)]
        M = ceil(log(0.01/3)/max(logs))
        bounds = [3*exp(M*q) for q in logs]
        assert max(bounds) <= 0.01
        margins = [margin(pad(data, overlap(j), eta, noise, eps), r)
                   for j in (1, 2, 3)]
        print(f"{eps:.3f}", M, *(f"{x:.8f}" for x in bounds+margins))
    # An entangled apparent pair can include a separable candidate.
    data2 = source(n, t, 0.6)
    print("u=0.6 nominal violation and rescaled F_r", margin(data2, 0), margin(data2, r))
    assert margin(data2, 0) > 0 > margin(data2, r)


if __name__ == "__main__":
    run()
