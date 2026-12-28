"""Finite checks for PC-15692. No simulation or fitted exponent."""
from fractions import Fraction as F
from math import fsum, gamma, pi, sin


def powers():
    for alpha in (F(1, 100), F(1, 4), F(1, 2), F(3, 4), F(99, 100)):
        H = (1+alpha)/2
        for i in (5, 10, 20):
            e = alpha/(2**i)
            h, theta, delta = H - e, F(1, 2) - e, e
            b = theta-delta/2
            s = (1+b)/(2-h)
            g = 1-1/s
            assert 0 < g < alpha/3 and b+h > 1
            assert (2*s-1)*(1-h/2) == b+h/2
            assert b+s*h == 2*s-1
            assert theta+h > 1 and g == (b+h-1)/(1+b)
            for p in (F(1, 2), F(1), F(2)):
                q = (3+3/alpha)/2
                a = (q-3)/(q-p)
                assert (alpha-(1-a)*q*(alpha/3))/a == p*alpha/3
        print(f"alpha={float(alpha):.2f} g={float(g):.8f} "
              f"target={float(alpha/3):.8f} pcrit={float(3/alpha):.6f}")


def packing():
    # On the N-grid, u consists of overlapping periodic sawteeth.
    # The last (largest) jump of each tooth is at a shifted point.
    N = 16384
    u = [sum(a*((k*i+offset) % N) for a, k, offset in
             ((18, 1, 0), (9, 3, 123), (6, 8, 337), (5, 16, 801)))
         for i in range(N)]
    scale = 18 + 9 + 6 + 5
    slope = 18 + 9*3 + 6*8 + 5*16
    assert max(u[(j+1) % N]-x for j, x in enumerate(u)) <= slope
    # For d grid steps, rise <= min(slope*d,scale*N).
    # Cubing gives an admissible one-sided exponent 1/3.
    A3 = slope*(scale*N)**2
    cases = drops = 0
    max_occ = F(0)
    for step in (1, 2, 5, 7, 12, 24):
        for size in (6, 9, 12, 15, 17, 22):
            lam = size*N
            m = lam**3//(8*A3*step)
            if m < 2:
                continue
            n = sum(x-u[(j+step) % N] > lam for j, x in enumerate(u))
            assert n*m <= N
            max_occ = max(max_occ, F(n*m, N))
            cases += 1
            drops += n
    assert cases >= 4 and drops
    print(f"packing cases={cases} counted drops={drops} "
          f"max m*Pr(drop)={float(max_occ):.6f}")


def transport_identity():
    # Periodic trapezoidal rule is exact here up to roundoff
    # because all products have frequencies <= 9 on a 64-point grid.
    from math import cos
    def u(x):
        return sin(x)+0.33*sin(2*x)+0.17*sin(3*x)
    def du(x):
        return cos(x)+0.66*cos(2*x)+0.51*cos(3*x)
    for r in (0.13, 0.29, 0.58, 1.29):
        points = [2*pi*j/64 for j in range(64)]
        adv = fsum(-u(x)*u(x+r)*(du(x)+du(x+r)) for x in points)/64
        deriv = fsum((u(x+r)-u(x))**2*du(x+r) for x in points)/128
        assert abs(adv-deriv) < 1.e-13 and abs(adv) > 1.e-6
    print("advection = derivative of signed S3 divided by 6: 4 tests passed")


def sine_sums():
    # Near zero the integrand is singular. Convergence need not be rapid.
    for alpha in (0.25, 0.5, 0.75):
        limit = gamma(1-alpha)*sin(pi*alpha/2)/alpha
        vals = []
        for m in (64, 512, 4096):
            r = 1/m
            K = 32*m
            val = r*fsum(sin(k*r)/(k*r)**(1+alpha) for k in range(1, K+1))
            vals.append(val)
        assert all(0 < v < limit for v in vals)
        assert vals[0] < vals[1] < vals[2]
        print(f"alpha={alpha:.2f} Kr=32 finite sums",
              *(f"{v:.7f}" for v in vals), f"full integral {limit:.7f}")


if __name__ == "__main__":
    powers()
    packing()
    transport_identity()
    sine_sums()
