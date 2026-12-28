"""PC-91105. Exhaustive rational interval certificates for one switch."""
from math import isqrt

S = 1 << 44


class BoxTooWide(Exception):
    pass


class I:
    """Closed intervals with integer endpoints in units of 1/S."""
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    @staticmethod
    def cast(a):
        return a if isinstance(a, I) else I(a * S, a * S)

    def __add__(self, b):
        b = I.cast(b)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        if isinstance(b, int):
            if b >= 0:
                return I(self.lo * b, self.hi * b)
            return (-self) * (-b)
        corners = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return I(min(corners)//S, -(-max(corners)//S))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = I.cast(b)
        if b.lo <= 0:
            raise BoxTooWide
        return self * I(S*S//b.hi, -(-S*S//b.lo))

    def __rtruediv__(self, b):
        return I.cast(b) / self


def root(x):
    x = I.cast(x)
    if x.lo < 0:
        raise BoxTooWide
    return I(isqrt(x.lo*S), isqrt(x.hi*S)+1)


def compare(t, y, s, small):
    h = root(8) + t
    z = 2*y / (h + root(h*h-4))
    return comparison_value(t, z, s, small)


def comparison_value(t, z, s, small):
    m, d = t*z, z*z
    if small:
        r, w = s, 1-s*t*t
    else:
        r, w = s/(t*t), 1-s
    W = root(1+r*m*(2+m))
    F = 1+r*m+W
    G = 2*(1+(1-r)*(m+m*(2+m)/(2*W))/F)
    U, V = 1+d-m, 1+d+m
    X = root(2*r*F*F+(1-r)*(1-r)*w*U)
    return 2*F*F-((1-r)*t*t/(1+root(w))+w*G)*((1-r)*root(w)*U+X*root(V))


def slope(yc, y, w):
    c = 10*yc/17
    u = c*c
    h = 1+root(8)*c
    m = 2*y/(h+root(h*h-4*u))
    d, r = m*m*u, u*(1-w)
    l = m/(1-d)
    mp = m*(1-l)
    W = root(1+r*m*(2+m))
    F = 1+r*m+W
    Fr, Fm = m+m*(2+m)/(2*W), r+r*(1+m)/W
    Frr = -(m*m*(2+m)*(2+m))/(4*W*W*W)
    Frm = 1+(1+m)/W-m*(2+m)*r*(1+m)/(2*W*W*W)
    M = l+2*mp*Fm/F
    R = 2*(1/(1-r)+Fr/F)
    Er = R+2*r*(1/((1-r)*(1-r))+Frr/F-Fr*Fr/(F*F))
    Rm = 2*(Frm/F-Fr*Fm/(F*F))
    E = r*R
    D = 1+w*E
    return (1-w*E)*(2*(1+E)-M)-2*w*u*((2*(1-w)+w*M)*Er-D*mp*Rm)


def certify(label, fn, dim):
    stack = [(I(0, S),)*dim]
    count = depth = 0
    bound = 10*S
    while stack:
        box = stack.pop()
        try:
            lo = fn(*box).lo
        except BoxTooWide:
            lo = 0
        if lo > 0:
            count += 1
            bound = min(bound, lo)
            continue
        i = max(range(dim), key=lambda j: box[j].hi-box[j].lo)
        x = box[i]
        if x.hi-x.lo <= S >> 18:
            raise ArithmeticError((label, [(a.lo, a.hi) for a in box]))
        mid = (x.lo+x.hi)//2
        for child in (I(x.lo, mid), I(mid, x.hi)):
            stack.append(box[:i]+(child,)+box[i+1:])
        depth = max(depth, S.bit_length()-(mid-x.lo).bit_length())
    print(f'{label}: {count} leaves, max dyadic level {depth}, lower bound {bound}/{S}')


def example(n):
    # kappa=a=1, b=51/50. Bracket s=r*t^2 by the squared root equation.
    t = 51*root(8)/50
    h = 3*root(2)+t
    z = 2/(h+root(h*h-4))
    m = t*z
    f2 = 1/(root(2)*z)
    lo, hi = 0, S
    for _ in range(30):
        mid = (lo+hi)//2
        s = I(mid, mid)
        r = s/(t*t)
        F = 1+r*m+root(1+r*m*(2+m))
        diff = 2*n*n*(1-r)*(1-r)*(1-s)-r*f2*F*F
        if diff.lo > 0:
            lo = mid
        elif diff.hi < 0:
            hi = mid
        else:
            break
    sign = comparison_value(t, z, I(lo, hi), False)
    if (sign.lo if n == 10 else -sign.hi) <= 0:
        raise ArithmeticError('example')
    print(f'example at gamma=1/{n}: C in [{sign.lo},{sign.hi}]/{S}')


if __name__ == '__main__':
    certify('C on [0,1]', lambda t, y, s: compare(t, y, s, True), 3)
    certify('C on [1,17/10]', lambda x, y, s: compare(1+7*x/10, y, s, False), 3)
    certify('-C at 7/2', lambda y, s: -compare(I.cast(7)/2, y, s, False), 2)
    certify('slope sign for t >= 17/10', slope, 3)
    certify('C at 5/2, s=1', lambda y: compare(I.cast(5)/2, y, I.cast(1), False), 1)
    certify('-C at 5/2, s=0', lambda y: -compare(I.cast(5)/2, y, I.cast(0), False), 1)
    for n in (100, 10, 1):
        example(n)
