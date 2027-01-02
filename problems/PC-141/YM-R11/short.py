"""Short-offset certificates for the periodic SU(2) two-cube test. Python 3.10+."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial, isqrt

SCALE = 10**12


def check(condition):
    if not condition:
        raise ArithmeticError("certificate check failed")


def down(x):
    return x.numerator * SCALE // x.denominator


def root_up(x):
    return Q(1 + isqrt(down(SCALE * x)), SCALE)


def decimal(x, upper=True):
    z = -((-x) * 10**8 // 1) if upper else x * 10**8 // 1
    return f"{z // 10**8}.{z % 10**8:08d}"


# Column order (1,1), (2,0), (2,1). Unlisted words have zero weight.
# Products of these trial weights are normalized separately for each offset.
TRIALS = {
    16: [
        {748:'XXYx yXYY', 2118:'XY', 452:'XZYz XzYZ ZXzY zXZY', 2553:'YX',
         645:'YYXy xYXX', 368:'ZXYz zXYZ'},
        {3316:'XX', 257:'XYXy XZXz XyXY XzXZ YXyX ZXzX yXYX zXZX',
         1156:'YXXy ZXXz yXXY zXXZ'},
        {450:'XXXYx xYXXX', 2187:'XXY YXX', 1479:'XYX', 218:'XYYXy yXYYX',
         29:'YXZXz YXzXZ ZXzXY zXZXY', 685:'YYXXy yXXYY',
         331:'YZXXz YzXXZ ZXXzY zXXZY'}],
    24: [
        {795:'XXYx yXYY', 1905:'XY', 355:'XZYz XzYZ ZXzY zXZY', 2171:'YX',
         714:'YYXy xYXX', 83:'YZXz YzXZ ZYzX zYZX', 577:'ZXYz zXYZ'},
        {3220:'XX', 200:'XYXy XZXz XyXY XzXZ YXyX ZXzX yXYX zXZX',
         1294:'YXXy ZXXz yXXY zXXZ'},
        {559:'XXXYx xYXXX', 1671:'XXY YXX', 1308:'XYX', 235:'XYYXy yXYYX',
         45:'YXZXz YXzXZ ZXzXY zXZXY', 703:'YYXXy yXXYY',
         499:'YZXXz YzXXZ ZXXzY zXXZY', 41:'ZXXYz ZYXXz zXXYZ zYXXZ'}]
}


def trace_path(word):
    points = [(0, 0, 0)]
    edges = set()
    for letter in word:
        x = list(points[-1])
        x['XYZ'.index(letter.upper())] += 1 if letter.isupper() else -1
        if tuple(x) in points:
            return None, None
        edges.add(frozenset((points[-1], tuple(x))))
        points.append(tuple(x))
    check(all(-5 <= a <= 5 for pt in points for a in pt))
    return points[-1], edges


def rectangle_table():
    lookup = {'': 0}
    for u, v in product('XYZxyz', repeat=2):
        if u.upper() == v.upper():
            continue
        for a in range(1, 5):
            for b in range(1, 6-a):
                side = u*a + v*b
                loop = side + side.swapcase()
                for i in range(len(loop)):
                    lookup[loop[i:] + loop[:i]] = a*b
    return lookup


AREAS = rectangle_table()


def reduced(word):
    while True:
        for letter in 'XYZxyz':
            pair = letter + letter.swapcase()
            if pair in word:
                word = word.replace(pair, '')
                break
        else:
            if not word or word[0] != word[-1].swapcase():
                return word
            word = word[1:-1]


def norm_lower(words, mass, face):
    # Hilbert-space geometry. Include all simple paths up to two extra steps.
    bound = {}
    for a, b in product(words, repeat=2):
        area = AREAS.get(reduced(a + b[::-1].swapcase()))
        bound[a, b] = -SCALE if area is None else down(face**area)
    for k in words:
        for i, j in product(words, repeat=2):
            if i >= j:
                continue
            x, y = bound[i, k], bound[k, j]
            if x+y > 0:
                d = (SCALE**2 - x*x)*(SCALE**2 - y*y)
                improved = (x*y - isqrt(d) - 1)//SCALE
                bound[i, j] = bound[j, i] = max(bound[i, j], improved)
    total = sum(mass.values())
    proj = {i: Q(sum(mass[j]*bound[i, j] for j in mass), SCALE*total)
            for i in words}
    return max(max(0, max(proj.values()))**2,
               sum(proj[i]*mass[i] for i in mass)/total)


def variances(s, c):
    vp = s + 4*c*c*s*s*(1 + 3*s)
    delta = 4*c*s*(1-c-5*c*s)
    return 4*vp - delta, delta


def trial(n, endpoint, specified, face, r, mu):
    edges = {}
    for length in (sum(endpoint), sum(endpoint)+2):
        for path in product('XYZxyz', repeat=length):
            word = ''.join(path)
            dst, e = trace_path(word)
            if dst == endpoint:
                edges[word] = e
    mass = {w: k for k, row in specified.items() for w in row.split()}
    check(mass.keys() <= edges.keys() and min(mass.values()) > 0)
    a = norm_lower(sorted(edges), mass, face)

    def estimate(refine):
        cost = sum(mass[i]*mass[j]*(r*((1+mu)**h - 1)
                   + (i == j or not refine)*(1-r)*mu**h)
                   for i, j in product(mass, repeat=2)
                   if (h := len(edges[i] & edges[j])))
        b = cost/(2*sum(mass.values())**2)
        check(0 < a <= 1 and b > 0)
        d = b/a
        ratio = Q(isqrt(down((1+d*d)*SCALE)) - down(d) - 1, SCALE)
        check(ratio > 0 and ratio**2 + 2*d*ratio <= 1)
        return a*ratio**n/4

    return estimate(True), estimate(False)


@lru_cache(None)
def cosine_upper(n, k):
    m = min(k % n, -k % n)
    x = 2*m*Q('3.141592653589793')/n
    return 1 + down(sum((-1)**j * x**(2*j)/factorial(2*j) for j in range(13)))


def spectral(n, rho, coeff, theta):
    # Interval bound for Y on a uniform mesh, entirely integer within the loop.
    # Each entry stores endpoints in units of h, a factor multiplying A+Bv,
    # and a subtracted factor multiplying theta, both rounded outward.
    alpha = (1-rho)**2/(2*rho)
    h = rho.denominator * 8192
    cells = []
    for u in range(rho.numerator, rho.numerator*8192+1, rho.numerator):
        l = u - rho.numerator
        cells.append((l, u, 1 + SCALE*u*(h-l)//(h*(h+l)),
                      SCALE*(h-u)**2//(2*h*u)))
    total = Q(0)
    multiplicity = 0
    for i in range(n//2+1):
        for j in range(i+1):
            m = (1+(0 < i < n//2))*(1+(0 < j < n//2))*(1+(i != j))
            multiplicity += m
            c1 = cosine_upper(n, i) + cosine_upper(n, j)
            c2 = cosine_upper(n, 2*i) + cosine_upper(n, 2*j)
            # a,b,t are upper-scaled A,B and exact theta in units of 1/(200*SCALE).
            a = c1*coeff[0] + c2*coeff[2]
            b = 2*SCALE*coeff[1] + c1*coeff[3]
            t = 2*SCALE*theta.get((i,j), 0)
            best = 0
            for l, u, pos, neg in cells:
                value = pos*(a*h+b*(u if b >= 0 else l)) - t*neg*h
                if value > best:
                    best = value
            y = Q(best, 200*SCALE**2*h)
            denom = alpha + 2 - Q(c1, SCALE)
            check(denom > 0)
            total += m*(Q(t, 200*SCALE) + y/denom)
    check(multiplicity == n*n)
    return total/(n*n)


def verify(n, b, c, rho, coeff, theta, cap):
    check(min(coeff) >= 0 and min(theta.values()) >= 0 and 0 < rho < 1)
    s = 1/(2*b)
    r = root_up(7*b/(7*b+3))
    mu, delta = variances(s, c)
    check(delta > 0 and r < 1)
    m = ((r+mu)**n + 2*(r+delta)**n + (r-delta)**n - 4*r**n)/8
    lo, hi = Q(0), Q(1)
    for j in range(80, 0, -1):
        lo, hi = b/(j+1+b*hi), b/(j+1+b*lo)
    face = Q(down(lo), SCALE)
    cost, _ = variances(s, 1/(2+18*s+24*s*s))
    offsets = [(1,1,0), (2,0,0), (2,1,0)]
    data = [trial(n, z, row, face, r, cost) for z, row in zip(offsets, TRIALS[n])]
    lower, control = zip(*data)
    lhs, prior = (sum(q*f for q, f in zip(coeff, row + row[2:]))/100
                  for row in (lower, control))
    rhs = m*spectral(n, rho, coeff, theta)
    t = rho**n
    q = max((i+(4-i)*t*t)/(i+(4-i)*t)**2 for i in range(1,5))**8
    print(f"N={n}, b>={b}, rho={rho}")
    print("M <=", decimal(m), "C >=", *(decimal(x, False) for x in lower))
    print("test >=", decimal(lhs, False), "hypothetical upper <=", decimal(rhs))
    print("control test value <=", decimal(prior))
    print("Q <=", decimal(q), flush=True)
    check(lhs > rhs > prior and q < cap < Q('0.96960'))


if __name__ == "__main__":
    # Machin formula with one lower and one upper partial sum.
    def atan(x, terms):
        return sum(Q((-1)**j, x**(2*j+1)*(2*j+1)) for j in range(terms))

    check(16*atan(5, 12)-4*atan(239, 5) > Q('3.141592653589793'))
    verify(16, Q(10), Q('.318'), Q('.655'), [1081,203,188,0],
           {(0,0):534, (1,0):202, (1,1):76}, Q(".94651595"))
    verify(24, Q(15), Q('.363'), Q('.754'), [569,82,268,586],
           {(0,0):972, (1,0):477, (1,1):254, (2,0):78, (2,1):38}, Q(".94686725"))
    verify(24, Q('14.85'), Q('.363'), Q('.737'), [570,74,262,626],
           {(0,0):878, (1,0):429, (1,1):235, (2,0):75, (2,1):30}, Q(".96887988"))
