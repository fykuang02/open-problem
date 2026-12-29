"""Exact interval checks for the droplet curvature and time-of-flight tests."""
from fractions import Fraction as Q


class Box:
    def __init__(self, l, h=None):
        self.l = Q(l)
        self.h = Q(l if h is None else h)
        assert self.l <= self.h

    @staticmethod
    def cast(x):
        return x if isinstance(x, Box) else Box(x)

    def __add__(x, y):
        y = Box.cast(y)
        return Box(x.l+y.l, x.h+y.h)

    __radd__ = __add__

    def __neg__(x):
        return Box(-x.h, -x.l)

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return y + (-x)

    def __mul__(x, y):
        y = Box.cast(y)
        v = x.l*y.l, x.l*y.h, x.h*y.l, x.h*y.h
        return Box(min(v), max(v))

    __rmul__ = __mul__

    def show(x, scale=10000):
        return (int((x.l*scale)//1), int(-((-x.h*scale)//1)))


def angular(large):
    p = q = Box(0, 1 if large else "0.01")
    t = Box("0.15", "0.22")
    c20, c22, c40, c42, c44 = [Q(i, 1000) for i in (37, 153, 3, 27, 124)]
    a = 1-2*p-q
    b = 7*q-1
    B = (1-c20*(3*q-1)-c40*(35*q*q-30*q+3)
         -c22*a*t-c42*a*b*t-c44*((1-q)*(1-q)-8*p*(1-p-q))*t*t)
    Bp = 2*c22*t+2*c42*b*t+8*c44*a*t*t
    Bq = -3*c20-c40*(70*q-30)+c22*t-c42*(7*a-b)*t-c44*(2*q-2+8*p)*t*t
    Bpp = -16*c44*t*t
    Bpq = 14*c42*t-8*c44*t*t
    Bqq = -70*c40+14*c42*t-2*c44*t*t
    H = -6*B + 2*(1-p)*Bp - 2*q*Bq
    Hp = -8*Bp + 2*(1-p)*Bpp - 2*q*Bpq
    Hq = -8*Bq + 2*(1-p)*Bpq - 2*q*Bqq
    L = 6*B+2*p*Bp+2*q*Bq
    T = -(1-8*p)*H-2*p*((1-p)*Hp-q*Hq)
    print("10^4 times enclosures of L and T:", L.show(), T.show())
    if not large:
        assert 0 < L.l and L.h < 7 and T.l > 0
    else:
        assert L.h < 9 and T.l > -61


def stability():
    r = Q(1, 10)
    beta = Q(22, 25)
    alpha = Q(10, 9)
    assert (1-Q(65, 7)*r*r)**2 > beta**2*(1+r*r)**5
    assert 53100*Q(17, 10)*Q(15, 100) > 13500
    assert 7*beta*2*13500*25000**4 > 35000**5
    assert 7*beta*600*13500*25000**4 > 114000**5
    assert 7*3200**4*1000 < 3*13500*35000**3

    def chord(j):
        return ((1-r)**(-j)+(1+r)**(-j))/2
    assert chord(4)+chord(7)/1000 < alpha

    # Thin in x, no transverse support condition.
    c = Q(3200**4, 13500*35000**3)
    r = Q(2, 100)
    v = 1-Q(165, 14)*Q(13, 100)**2/(1-r)**7-Q(61, 7)*c/(1-r)**8
    u = chord(4)+3*c/(1-r)**7
    print("Transverse moment test, v and u", float(v), float(u))
    assert v > Q(768, 1000) and u < Q(1005, 1000)
    assert v/u > Q(19, 25) and beta/alpha > Q(19, 25)

    for ratio in (Q(1), Q(6, 5)):
        R3 = Q(48, 17)/ratio**2
        R4 = Q(20)/(1+ratio)/(3+Q(2, 8)+Q(1, 27))/ratio**2
        R5 = 4/ratio**3
        bound = Q(7, 3)*Q(19, 25)*min(R3, R4, R5)
        print("Population ratio", ratio, "minimum threshold", bound, float(bound))
        if ratio == 1:
            assert bound > Q(5) > Q(29, 13)**2
            ms = 8
        else:
            assert bound > Q(34, 10) > Q(27, 15)**2
            ms = 27
        assert Q(27, 15)**2*7*beta*600*13500*25000**4 > 6*35000**5
        assert (30*Q("3.1415926")*ms/1000)**2*(bound-Q(27, 15)**2) > 1
        print("Undamped e-folding upper limit (ms)", ms)


def flight():
    # The square root is enclosed by bisection, with exact rational endpoints.
    def root(x):
        def lower(t):
            l, h = Q(0), Q(100)
            assert 0 <= t < h*h
            for _ in range(50):
                j = (l+h)/2
                if j*j <= t:
                    l = j
                else:
                    h = j
            return l, h
        return Box(lower(x.l)[0], lower(x.h)[1])
    pi = Box("3.1415926", "3.1415927")
    for ms in (15, 20, 25):
        u = pi*Q(30*ms, 1000)
        w = Q(2, 3)*u*u
        low = root(1+w+Q(2, 3)*(root(1+u*u)-1))
        high = root(w+root(1+w))
        bounds = Box(low.l, high.h)
        gain = 1+Q(112, 17)*(low.l-1)
        print("ms", ms, "10^4 times b interval", bounds.show(),
              "gain lower bound rounded down at 0.01", int(gain*100)/100)
        if ms == 25:
            assert gain > 10
            assert gain/low.l > 4


if __name__ == "__main__":
    angular(False)
    angular(True)
    stability()
    flight()
