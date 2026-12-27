"""Exact scalar certificates and finite diagnostics for ENDPOINT.md, Python 3.10+.

No floating-point constants or third-party dependencies. Each endpoint is
checked separately. A printed margin is rounded down in units of 10^-15
for the squared comparison, not for the endpoint itself.
"""
from fractions import Fraction as Q
from math import factorial
from itertools import product


def check(ok, *label):
    if not ok:
        raise ArithmeticError(label)


def pi_bounds():
    # tan(2a)=5/12, tan(4a)=120/119 for a=atan(1/5).
    # Hence tan(4a-atan(1/239))=1. This angle is in (0,pi/2).
    t = Q(120,119)
    check((t-Q(1,239))/(1+t/239) == 1, "Machin")
    def atan(q, n):
        return sum(Q((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(n))
    # Even counts end with a negative term, odd counts with a positive one.
    low = 16*atan(5, 14)-4*atan(239, 5)
    high = 16*atan(5, 15)-4*atan(239, 4)
    p = Q(3141592653589793, 10**15)
    q = p + Q(1, 10**15)
    check(3 < p < low < high < q < Q(22, 7), "pi bounds")
    return p, q


def endpoints():
    p, q = pi_bounds()
    check(5*81 < 2*p*7*16 and q*q < 12, "disk and small-d estimates")
    check(10*p*7 > 25, "monotonicity in U")
    check(Q(1, 2)+4/p**2 < 1, "point constraint")
    entries = [(16,91,100), (18,21,25), (24,29,40), (32,161,250),
               (64,127,250), (68,1,2), (144,2,5), (825,1,4),
               (1951,1,5), (12220,1,8), (29537,1,10), (466431,1,20)]
    squares = [(10**8,7,500,12), (10**10,17,10000,34),
               (10**12,97,500000,100)]
    for U, a, b, l in [(*e,0) for e in entries]+squares:
        w = U-9
        d = Q(a,b)
        check(5 < 2*p*w*d*d, "density above trial point")
        if l == 0:
            # sinc decreases on [0,pi]. From the first omitted (negative)
            # term onward the absolute Taylor terms decrease for t<=pi.
            z = p*d
            sinc_hi = sum((-1)**i*z**(2*i)/factorial(2*i+1) for i in range(11))
            value = 4*(1-sinc_hi)
        else:
            H = sum(Q(1,i) for i in range(1,l))
            check(l*l*d > 1, "positive numerator")
            value = (1-1/(l*l*d))/((1+2*H/p)*l*l)
        y = value - Q(min(7, 2/d-3, 4/d-9), w)
        margin = y*y - 40*q/w
        check(type(margin) is Q, "exact arithmetic")
        check(y > 0 and margin > 0, "strict endpoint", U,d,l)
        if U == 12220:
            # The chord test at a fixed rational trial point remains
            # valid uniformly for every larger U, including U nonintegral.
            x = Q(1,124)
            check(d == Q(1,8) and 0 < x < d and 4*x < p, "trial point")
            gap = value - 2*q*x - (5/x+7)/w
            check(type(gap) is Q and gap > Q(1,2000000), "chord margin")
            print("PASS uniform chord test at 1/124, floor(10^12 * gap)",
                  (10**12*gap)//1)
        print("PASS U >=", U, "d* <", d, "tile", l or "rows",
              "floor(10^15 * margin)", (10**15*margin)//1)


def singlet_checks():
    # N_i = twice the singlet projector on spins 0 and i, in a real basis.
    def swap(s, i):
        return s ^ (((s ^ (s >> i)) & 1) * (1+(1 << i)))
    def twice(v, i):
        return [x-v[swap(s,i)] for s,x in enumerate(v)]
    n = 32
    for i in range(1,5):
        for s in range(n):
            col = [int(k == s) for k in range(n)]
            v = twice(col,i)
            check(twice(v,i) == [2*x for x in v], "projection")
            for j in range(1,5):
                if i != j:
                    check(twice(twice(v,j),i) == v, "overlap")
    # Spin modes at site x followed by those at y. Compute the single
    # row of the directed transfer from two singles to a double at x.
    def toggle(state, i):
        return state ^ (1 << i), (-1)**((state & ((1 << i)-1)).bit_count())
    row = []
    for sx, sy in product(range(2), repeat=2):
        word = (1 << sx) | (1 << (2+sy))
        if sx == sy:
            row.append(0)
        else:
            mid, a = toggle(word, 2+sy)
            out, b = toggle(mid, sy)
            check(out == 3, "transfer")
            row.append(a*b)
    check(row == [0,1,-1,0], "directed singlet", row)
    for r in range(5):
        check((1+r)*(5-r) <= min(5+3*r, 7+r, 9), "star")
    for c, b in [(5,3), (7,1), (9,0)]:
        check(-2*c+4*b <= 2, "double coefficient")
    check(Q(2,7) < 1, "Young")
    print("PASS singlet signs, 384 ordered projector overlaps and local coefficients")


if __name__ == "__main__":
    singlet_checks()
    endpoints()
