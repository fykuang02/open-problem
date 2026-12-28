"""Finite consistency checks of the two-scale proof. Python standard library."""
from fractions import Fraction as F
from math import pi, sin, sqrt
from itertools import product


def powers(lam):
    H = F(3, 2) - lam/6
    cut = F(6, 5)
    exponents = {
        "output": lam,
        "time term": F(8, 3)-2*lam/3,
        "low rho": 1-lam/6+cut/2,
        "low exceptional rho": 1+4*lam/3,
        "time inside rho": F(8, 3)-lam/6-cut/6,
        "second partner": F(4, 3)-lam/27,
        "product inside rho": F(19, 12)-lam/6,
        "high rho": F(4, 3)+lam/3,
    }
    margins = {name: t-H for name, t in exponents.items()}
    assert min(margins.values()) > 0
    print("lambda", lam, "H exponent", H)
    print("excess powers", " ".join(f"{k}={v}" for k, v in margins.items()))
    return H


def algebra():
    # Test the difference between (17) and the retained sum, including
    # the terms with two distinct deviations and the linear incoming term.
    choices = [F(3, 4), F(5, 4), F(7, 5)]
    signs = [1, -1, -1]
    b = F(2, 7)
    w = [F(5, 11), F(2, 11), F(4, 11)]
    for t, x, y, z in product(choices, repeat=4):
        E = [x, y, z]
        d = [e-t for e in E]
        l = [a*(1/e-1/t) for a, e in zip(w, E)]
        g = [a-b for a in l]
        raw = x*y*z*sum(a*h for a, h in zip(signs, l))
        keep = err = 0
        for i, a in enumerate(signs):
            j, k = (i+1)%3, (i+2)%3
            N = t*w[i]*d[i]**2/E[i]
            keep += a*(t**3*l[i]-N)
            err += a*(E[i]*g[i]*(t*(d[j]+d[k])+d[j]*d[k])
                      + b*(d[i]*t*(d[j]+d[k])+E[i]*d[j]*d[k]))
        err -= 2*t*t*b*d[0]
        assert raw == keep+err
    print("81 signed partner expansions passed")


def kernels():
    # Conditional densities have an additional W(k)^(-1) factor.
    for lam in [F(4, 3), F(3, 2)]:
        vals = []
        for n, a, b in product([12, 24, 48], [1., 1.5, 2.], [1., 1.5, 2.]):
            delta = 2.**(-n)
            k, z = a*delta**float(lam), b*delta
            # cos(pi*k)-cos(pi*z), with reduced cancellation
            u = 2*sin(pi*(z+k)/2)*sin(pi*(z-k)/2)
            v = 4*sin(pi*k)*sin(pi*z)
            assert u*u-v < 0
            vals.append(2*sqrt(k*z)/sqrt(u*u+v))
        print(f"lambda {lam}  sqrt(kz) K2 on opposite edges: "
              f"{min(vals):.10f} to {max(vals):.10f}")
        assert min(vals) > 0.31 and max(vals) < 0.33


def test_weight():
    # w(y)=a+b*y^(2/3) with unit zeroth moment and zero 2/3 moment.
    v = (2**(5/3)-1)*3/5
    z = (2**(7/3)-1)*3/7
    a, b = z/(z-v*v), -v/(z-v*v)
    assert abs(a+b*v-1) < 1e-12 and abs(a*v+b*z) < 1e-12
    print(f"acoustic test moments {a+b*v:.10f} {abs(a*v+b*z):.10f}")


if __name__ == "__main__":
    assert powers(F(4, 3))-powers(F(3, 2)) == F(1, 36)
    algebra()
    kernels()
    test_weight()
