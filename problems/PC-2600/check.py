"""PC-2600. Exact arithmetic checks on a synthetic six-island circuit."""
from fractions import Fraction as Q

C = list(map(Q, [1, 2, 1, 2, 3, 1]))
G = [Q(2, 3), Q(1), Q(2), Q(1), Q(2, 3), Q(1)]
L = [Q(1, 3), Q(2, 5), None, Q(1, 2), Q(2, 3)]
H = list(map(Q, [2, 3, 2, 1, 4]))  # lateral graphite conductances
h = Q(1)  # scale for added capacitance


def port(z, x):
    # z > 0. x multiplies G in the added admittance.
    mat = [[Q() for _ in range(12)] for _ in range(12)]

    def branch(i, j, y):
        mat[i][i] += y
        mat[j][j] += y
        mat[i][j] -= y
        mat[j][i] -= y

    for i in range(6):
        branch(i, i + 6, z * C[i] + (1 + x) * G[i])
        if i < 5:
            branch(i + 6, i + 7, H[i])
            if L[i]:
                branch(i, i + 1, 1 / (z * L[i]))
    # Fix v_2=1, v_3=0. Solve Kirchhoff equations on free nodes.
    free = [i for i in range(12) if i not in (2, 3)]
    m = [[mat[i][j] for j in free] + [-mat[i][2]] for i in free]
    for i in range(len(m)):
        assert m[i][i] > 0
        m[i] = [x / m[i][i] for x in m[i]]
        for j in range(len(m)):
            if j != i:
                m[j] = [a - m[j][i] * b for a, b in zip(m[j], m[i])]
    v = [Q() for _ in range(12)]
    v[2] = Q(1)
    for row, i in zip(m, free):
        v[i] = row[-1]
    currents = [sum(a*b for a, b in zip(row, v)) for row in mat]
    assert all(currents[i] == 0 for i in free)
    assert currents[2] == -currents[3] > 0
    return currents[2]


def test(z):
    a = z / h
    y, y1, y2 = (port(z, j*a) for j in range(3))
    d = (y1 - y) / a
    r = (y2 - y) / (2*a*d)
    rho = max(g / (g + z*c) for c, g in zip(C, G))
    b = (1 + a*rho) / (1 + 2*a*rho)
    assert b <= r <= 1

    def f(w):
        return a*w / ((2*a+1)*w - a - 1)

    lo = d * f(r)
    hi = d * ((1-r)*f(b) + (r-b)) / (1-b)
    exact = y - port(z, -1)
    assert 0 < lo <= exact <= hi
    assert lo >= d and hi <= d*(1 + a*rho)/(1-rho)
    # Same two controls with only a +/-10% calibration interval.
    # Add j*P and assume 9/10 <= G_i/P_i <= 11/10 in these units.
    P = [g/h for g in G]
    minus, plus = Q(9, 10), Q(11, 10)
    rh = max(z*p/(minus*p+z*c) for c, p in zip(C, P))
    bottom = (1+rh)/(1+2*rh)

    def transfer(t, x):
        return t*x/((2+t)*x-1-t)

    d1 = y1-y
    assert r >= bottom
    lower = d1 * transfer(minus/z, r)
    upper = y
    if (plus/z)*rh < 1:
        upper = d1*((1-r)*transfer(plus/z, bottom)
                    + (r-bottom)*transfer(plus/z, 1))/(1-bottom)
    assert lower <= exact <= upper
    return y, lo, exact, hi, lower, upper


def run(s, u):
    y, lo, exact, hi, ll, hh = test(s)
    w, l2, e2, h2, ll2, hh2 = test(u)
    denom = y/s - w/u
    assert denom > 0
    cap = sum(C[:3]) * sum(C[3:]) / sum(C)
    assert (y - exact)/s <= cap and (w-e2)/u <= cap
    universal = 1 - cap*(u-s)/(u+s)/denom
    bounds = (max(universal, (lo/s-h2/u)/denom),
              (exact/s-e2/u)/denom, min(Q(1), (hi/s-l2/u)/denom))
    if s == Q(1, 8):
        print(f"At s=1/8, capacitive ceiling alone gives {float(universal):.8f}")
    assert bounds[0] <= bounds[1] <= bounds[2] and bounds[1] < 1
    robust = (max(universal, (ll/s-hh2/u)/denom), min(Q(1), (hh/s-ll2/u)/denom))
    assert robust[0] <= bounds[1] <= robust[1]
    if s in (Q(2), Q(4)):
        print(f"10% calibration bracket at s={s}:", *(f"{float(x):.8f}" for x in robust))
    return bounds


if __name__ == "__main__":
    for k in range(-10, 10):
        s = Q(2)**k
        row = run(s, 4*s)
        if k in (-6, -3, -2, -1, 0, 1, 2, 4):
            print(f"s={str(s):>4}", *(f"{float(x): .8f}" for x in row))
    print("20 exact two-rate brackets passed, u=4s.")
