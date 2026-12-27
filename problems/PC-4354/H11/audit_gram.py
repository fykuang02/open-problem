"""Independent exact W1-W5 audit. Integer minors and cofactors."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json

root = Path(__file__).resolve().parent
I = range(8)
A, mu = Q(813065, 10**6), Q(1041466727786596844, 576460752303423488)
N = 17
m = (1, 0, 0, 0, 0, 0, 0, 1)
r = [1 + Q(c, 2) for c in m]
xi = [Q(c, 4) for c in m]
u = sum(w*w for w in r) / N**2


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def det(B, rows):
    # Leibniz sum by successive row expansion on subsets of columns.
    # At each step the sign is the parity of earlier columns to the right.
    sums = {0: 1}
    for i in rows:
        new = {}
        for used, value in sums.items():
            for j in rows:
                if (used >> j) & 1:
                    continue
                term = B[i][j] * value
                mask = used | (1 << j)
                parity = (used >> (j + 1)).bit_count() % 2
                new[mask] = new.get(mask, 0) + (-term if parity else term)
        sums = new
    return next(iter(sums.values()))


def certify(name, scale, theta, t, target):
    data = json.loads((root / name).read_bytes())
    check(data["scale"] == scale and type(data["scale"]) is int, "scale")

    def row(values, n):
        check(len(values) == n and all(type(a) is int for a in values), "data")
        return [Q(a, scale) for a in values]

    def symmetric(key):
        top = [row(v, 8) for v in data[key]]
        B = top + [v[::-1] for v in reversed(top)]
        check(len(B) == 8 and all(B[i][j] == B[j][i] for i in I for j in I), key)
        return B

    lam, b, w, *alpha = row(data["params"], 7)
    check(lam > 0 and b > 0, "multipliers")
    alpha += alpha[::-1]
    G, Y = symmetric("G"), symmetric("Y")
    # W3 and the two cuts directly from the numbers of interior sites.
    check(all(0 <= xi[i] <= r[i]**2 and (r[i]-r[j])**2 <= xi[i]+xi[j]
              for i in I for j in I), "weight cost")
    C = sum(weight*((64-area)*(A + 7*mu/8)-64*t)/sides for weight, area, sides in
            ((1-theta, 48, 2), (theta, 36, 4)))
    value = lam*C - 8*N*N*t
    # Subtract the trace cost and bound each coefficient of the residual.
    error = Q(0)
    for i, j in product(I, repeat=2):
        a = -alpha[i] if i == j else Q(0)
        if abs(i-j) == 1:
            a = lam + ((r[i]-r[j])**2 + w*(m[i]+m[j])) / 4
        error += abs(a + G[i][j] - sum(G[i][k]*Y[k][j]+Y[i][k]*G[k][j] for k in I))
        value -= 2*G[i][j]*sum(Y[j][k]*Y[k][i] for k in I)
    value -= 2*error

    # Integer Sylvester criteria and diagonal inverse entries by cofactors.
    def scaled(q):
        x = 2*scale*q
        check(x.denominator == 1, "integer scaling")
        return x.numerator

    B = [[scaled(a) for a in v] for v in G]
    T = [[2*a for a in v] for v in B]
    for i in I:
        T[i][i] += scaled(2*N*r[i] - 32*12*t*(r[i]**2-xi[i]) - m[i]*b)
    check(all(det(D, range(k)) > 0 for D in (B, T) for k in range(1, 9)), "SPD")
    for i in I:
        W = [v[:] for v in T]
        W[i][i] += scaled(m[i]*b/2)
        minor = det(T, [j for j in I if j != i])
        free = Q(2*scale*minor, det(T, I))
        constrained = Q(2*scale*minor, det(W, I))
        check(0 < constrained <= free, "cofactor")
        # Minimize the two vector forms, then the quadratic in p.
        site = lam*((1-theta) + theta*(1-Q(m[i], 2)))
        normal = lam*((1-theta) + theta*(1-m[i]))
        loss = r[i]**2 + 4*normal - w*m[i]
        cost = m[i]*b/2 - 384*t*xi[i] - constrained*(4*(r[i]**2+site))**2
        linear = cost - 2*mu*site - 2*alpha[i]
        square = 8*site - cost
        check(square > 0, "scalar convexity")
        value -= (free*loss**2 + linear**2/square) / 4
    check(value > Q(1, 25), "W4")
    side = 512
    gain = (32*t + 4*value/(N**2*(1+12*u))) * (2*side*(side-1))/(8*side)**2
    check(gain > t and t-A == target, "array contradiction")
    print("PASS", name, "16 positive leading minors, 16 inverse diagonals by cofactors")
    print("Floors in billionths, W5 and per-site slack", int(10**9*value),
          int(10**9*(gain-t)), "bound", target)


if __name__ == "__main__":
    check(u == Q(21, 578), "activity")
    certify("weighted.json", 10**7, Q(0), Q(4065, 10**6), -Q(809, 1000))
    certify("perimeter.json", 10**9, Q(1, 2), Q(4165, 10**6), -Q(8089, 10000))
