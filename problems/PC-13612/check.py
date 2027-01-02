"""PC-13612. Maxwell kinetic closure, dimensionless radial coordinate.
Python 3, NumPy only. The a posteriori estimates use ordinary double precision.
"""
import math
import numpy as np

sp = math.sqrt(math.pi)
b = math.sqrt(2 / math.pi)
rt = math.sqrt(2)
R = 9.


def grid(n):
    e = np.linspace(0., R, n+1)
    x = 0.5*(e[1:]+e[:-1])
    p = x*x*np.exp(-0.5*x*x)
    p /= p.sum()

    def kernel(v):
        y = p*v
        t = np.cumsum((y/x)[::-1])[::-1]
        return sp*(np.cumsum(y)/x + np.r_[t[1:], 0.])

    d = kernel(np.ones(n))
    f = np.array([math.erf(u/rt) for u in e])
    de = np.r_[rt, sp*f[1:]/e[1:]]
    t = b*np.exp(-0.5*e*e)
    mass = np.diff(f-e*t)
    inv = -np.diff(t)
    tail = math.erfc(R/rt)+(R+R*R+2)*t[-1]
    assert mass.min() > -1.e-14 and np.all(np.diff(de) < 0)
    # A trial on [0,R), zero on [R,infinity).
    def trial(zeta, w):
        y = (1+0.5*zeta)*d-1j*w
        u = 1/y
        if zeta:
            for _ in range(22):
                u = (1 - zeta*(kernel(u)-0.5*d*u))/y
        return u

    def evaluate(zeta, w):
        u = trial(zeta, w)
        m = np.abs(u).max()
        cum = np.r_[0., np.cumsum(u*mass)[:-1]]
        cum[1:] /= e[1:-1]
        c = sp*(cum+np.cumsum((u*inv)[::-1])[::-1])
        r = np.abs(1+(1j*w-de[:-1])*u-zeta*c)
        r += (de[:-1]-de[1:])*(np.abs(u)+zeta*m)
        r2 = np.sum(np.abs(mass)*(1+e[1:])*r*r)
        r2 += tail*(1+zeta*sp*m/R)**2
        return np.sum(mass*u.real), math.sqrt((1+2*b)*r2)
    return evaluate


def run():
    fast = grid(1024)
    fine = grid(65536)
    print("zeta   S(0)      trial h    sqrt(2) h  h/(1+zeta)   h limits    gaps after error")
    for a in (0., .1, .15, .18, .2, .5, 1.):
        lo, hi = 0., 3.
        peak = fast(a, 0.)[0]
        for _ in range(24):
            w = (lo+hi)*.5
            if fast(a, w)[0] > peak*.5:
                lo = w
            else:
                hi = w
        h = round((lo+hi)/2, 5)
        if a == 1.:
            fine = grid(262144)
        s0, err0 = fine(a, 0.)
        lo, hi = h-.002, h+.002
        sl, el = fine(a, lo)
        sh, eh = fine(a, hi)
        gaps = (sl-el-(s0+err0)*.5, (s0-err0)*.5-sh-eh)
        print(f"{a:5.2f}  {s0:.6f}  {h:.5f}    {rt*h:.5f}     {h/(1+a):.5f}    "
              f"[{lo:.5f},{hi:.5f}]   {gaps[0]:.2e}, {gaps[1]:.2e}")
        assert min(gaps) > 0
        assert hi < 1+a
        if a == .15:
            assert hi*rt < 1.5
        if a == .18:
            assert lo*rt > 1.5


def comparison():
    # Etrych et al., arXiv:2508.06493v2, Fig. 2 bottom right.
    x, y = 295.727, 163.926
    xaxis = (x-293.)/83.912
    width = lambda v: (259.320-v)/(259.320-41.758)
    solid = width(np.interp(x,[291.320,298.875],[188.758,187.508]))
    dotted = width(np.interp(x,[293.840,296.355],[172.016,170.984]))
    obs = width(y)
    W = 8*b/(3*math.pi*math.sqrt(.44*4))
    print("Figure coordinate, width, bar, solid, dotted, obs/solid, obs/dotted")
    print(xaxis, obs, width(159.285)-obs, solid, dotted, obs/solid, obs/dotted)
    print("Nominal W/En, stationary W/En, mobile direct, mobile coherent")
    print(W, W/rt, W*.92132, W*1.73653)


if __name__ == "__main__":
    run()
    comparison()
