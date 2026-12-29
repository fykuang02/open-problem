"""Rational comparisons for ROUNDING.md, BASE.md, MIDDLE.md and README.md."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from gates import require


def allowance():
    u, eps, tau = F(1, 2**53), F(1, 2**44), F(1, 10**10)
    c, m, s, B, a2 = F(101, 100), 222, 15, 2000, 1 + eps
    g, gd, sigma = c*(m+3)*u, c*(m*m+B+3)*u, c*4*u
    h = 1 + g*s
    dl, dr, dd = F("1.2e-11"), F("2.4e-11"), F("9e-11")
    require(a2*m*((1+h)*g + sigma*h*h) < dl, "left")
    require(a2*(2*(1+h)*m*g + 4*sigma*s*h*h) < dr, "right")
    require(s*gd < dd, "dot")
    require(a2**16*(tau + c*16*eps) < c*tau, "polar")
    v, tiny = F("1.0001"), F("1e-200")
    require((1+tau)*(1 + F("1e-9"))**17 < v, "telescoping")
    require(256*v*(16*dr+dd) + c*tau + tiny < F("1.23e-7"), "16 steps")
    require(256*v*(6*dl+7*dr+dd) + c*tau + tiny < F("8.47e-8"), "13 steps")
    bare = F("6.27e-8")
    require(240*(v*(5*dl+dd)+c*tau) + c*73*u*240*v + tiny < bare, "bare")
    delta = F("8.5e-8")
    require(F("8.47e-8")+16*4*u*v+tiny < delta, "symmetric part")

    def gamma(k):
        return k*u/(1-k*u)

    b = F("1.00001")
    small = F("1e-12")
    require(2*((40+2*8)*(16*b)**2*(4*b)**2 + 2*4*(16*b)**4*b*b) < 1510000,
            "first layer absolute sum")
    f = F("3.8e-7")
    require(1510000*gamma(2200)+small < f,"first layer arithmetic")
    d = F("1e-10")
    a = 1+d
    t = 1+delta
    k = F("64.01")
    ep, ej = F("5e-13"), F("1.5e-9")
    require(gamma(16)*256*a*a+tiny < ep and 64*a*a+ep < k, "pull")
    require((gamma(2200)*k*k+2*k*ep)*t*t+small < ej, "join")
    require(a**4*t*t+ej < b, "reduced Frobenius norm")
    j, p = F("2.4e-6"), F("5e-7")
    require((640+32*16)*a*a*ej + 32*16*a*a*4*u*b
             + gamma(1100)*(16*a)**2*72*b*2 + small < j, "second layer arithmetic")
    require(9*(2*ej + gamma(2200)*((16*a)**2+16)**2*b+small) < p, "penalty arithmetic")

    # Compare to the exact references, then to the stationary state.
    pair = a**6*(2*delta+delta**2)+6*a**5*d
    # For a difference of two J terms and the penalty, change the strip
    # inputs at fixed exact gates first, then change the gates.
    second = (72*F("0.30")+9*F("0.30")**2)*(2*delta+delta**2)
    second += (144*6+9*32)*a**7*d*t*t
    single = F("2e-12")
    double = F("3e-12") + 16384*F("1e-12")
    station = (184 + 2*2*104)*single + (8+2*2*4)*double
    station += 2*(72*F("0.30")+9*F("0.30")**2)*(single+double)
    total = (bare+2*f+2*(2*j+p)+208*pair+2*second+station)/16
    cap = F("4e-6")
    require(total < cap, "total")
    print(f"per-site budget {float(total):.12g} < {float(cap)}")
    return cap


if __name__=="__main__":
    allowance()
