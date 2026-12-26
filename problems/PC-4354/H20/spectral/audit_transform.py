"""Independent arithmetic audit of three H20 spectral certificates.

Run python -B audit_transform.py with Python 3.10+ and NumPy. Only the public
multipliers.txt table is read. No code or results are imported from the main
verifier. The constants below identify the claims being tested.

This implementation uses the full complex grid, a normalized mixed-radix
integer transform, a longer geometric expansion and a direct Bernstein
product. It checks the finite inequalities for the selected witnesses.
The proofs of the operator inequalities and the transfer to larger grids
are separate analytic inputs.
"""
from collections import Counter
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

import numpy as np


# (grid, minimum L, U_max x 1000, F x 10^6, claimed margin floor x 10^15)
CASES = (
    (40, 40, 501, 164953, 125264713502),
    (52, 52, 510, 174028, 133881903928),
    (384, 768, 510, 180996, 267603817829),
)
S = 1 << 25             # energy table cosine units, shared with the witness
T = 10**6               # multiplier units
D = 1 << 30             # butterfly units
P = 1 << 27             # units after the final rounding
RADIUS = 22             # Fourier component error in units of 1/P
ORDER = 20              # terms of the geometric expansion
A = 1_600_000           # expansion center in multiplier units
SHIFT = 127_500         # U_0/4 in multiplier units
U0 = Q(51, 100)
NU = Q(7, 16)
REPORT = 10**15
LIMIT = 1 << 63


def check(ok, what):
    if not ok:
        raise ArithmeticError(what)


def ceil(x):
    return -((-x) // 1)


def report(label, x, upper=False):
    y = REPORT * x
    print(label, ceil(y) if upper else y // 1, flush=True)


def arctan_sum(n, length):
    return sum(Q((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(length))


def cosines(B):
    # Machin bounds and a degree-20 cosine polynomial evaluated by recurrence.
    lo = 16*arctan_sum(5, 12) - 4*arctan_sum(239, 7)
    hi = 16*arctan_sum(5, 13) - 4*arctan_sum(239, 6)
    pi = Q(15707963267949, 5000000000000)
    check(Q(314, 100) < lo < hi < pi < Q(22, 7), "pi")
    check((pi-lo)/2 + Q(8, 5)**22/factorial(22) < Q(1, D), "trig precision")
    check(B % 4 == 0, "grid parity")
    c = []
    for k in range(B//4 + 1):
        angle2 = (2*pi*k/B)**2
        p = Q(1)
        for j in range(20, 0, -2):
            p = 1 - angle2*p/(j*(j-1))
        c.append(max(0, p))
    check(c[0] == 1 and c[-1] == 0 and max(c) == 1, "cosine endpoints")
    c += [-x for x in c[-2::-1]]
    c += c[-2:0:-1]
    # Each real entry is within 2 units at both precisions.
    return [int(S*x) for x in c], np.array([int(D*x) for x in c], dtype=np.int64)


def witness(c):
    rows = [tuple(map(int, s.split())) for s in
            Path(__file__).with_name("multipliers.txt").read_text("ascii").splitlines()]
    check(len(rows) == 321 and all(len(r) == 3 for r in rows), "table")
    freq = Counter(-2*(x+y) for x in c for y in c)
    # No folding. The index array maps every original momentum pair to
    # its energy class. Entries with the same energy use the same witness.
    energies = sorted(freq)
    index = {y: j for j, y in enumerate(energies)}
    ids = np.array([[index[-2*(x+y)] for y in c] for x in c], dtype=np.int64)
    nodes = []
    for y in energies:
        b = Q(40*y, S) + 160
        i = int(b)
        z = b-i
        check(0 <= b <= 320, "energy interpolation")
        q, h, r = [((1-z)*v + z*w) // 1
                   for v, w in zip(rows[i], rows[min(i+1, 320)])]
        check(2*q >= T and h >= 0 and 2*(h+SHIFT) <= 3*T, "q, h")
        check(20*abs(q-A) <= 11*(q+A), "series ratio")
        nodes.append((y, freq[y], q, h, r))
    return ids, nodes


def bounded(x, limit):
    return max(int(x.max()), -int(x.min())) <= limit


def mixed_transform(B, cosine):
    # B = m n with n a power of two. Write j = a + m b and k = c + n d.
    # First transform b -> c. Then combine the m outputs with twiddles
    # exp(-2 pi i k a / B). A transpose between passes handles the other axis.
    stages = (B & -B).bit_length() - 1
    n = 1 << stages
    m = B//n
    check(1 <= stages <= 7 and 1 <= m <= 13, "radix bounds")
    reverse = np.array([int(f"{j:0{stages}b}"[::-1], 2) for j in range(n)])
    perm = (np.arange(m)[:, None] + m*reverse[None, :]).ravel()
    minus_sine = np.roll(cosine, -B//4)
    check(bounded(cosine, D), "twiddle bounds")
    # Twiddle components have magnitude <= D, data components <= 3.1 D.
    # Products are divided by D before summing up to 13 terms.
    bound = 31*D//10
    check(2*bound*D < LIMIT and 13*(2*bound+1) < LIMIT, "butterfly range")

    # Bound the complex error in units of 1/D. Every exact normalized
    # intermediate has magnitude <= 3. Twiddle error is < 3/D.
    # Propagated error does not grow under an exact normalized stage.
    # New error per binary stage is <= 3*(3+144/D)/2 + 3 < 8.
    # For the odd combination it is <= 3*(3+144/D) + 3 < 13.
    # Here 3 covers component floors before and after division (2 sqrt 2).
    err = 1 + 2*(stages*8 + 13)
    check(err <= 144 and (err+4)*P <= RADIUS*D, "transform error")

    def transform(z):
        x = z.copy()
        y = np.zeros_like(x)
        for _ in range(2):
            x = x.T[:, perm].copy()
            y = y.T[:, perm].copy()
            for j in range(stages):
                s = 1 << j
                xr = x.reshape(-1, 2*s)
                yr = y.reshape(-1, 2*s)
                u = cosine[:B//2:B//(2*s)]
                v = minus_sine[:B//2:B//(2*s)]
                check(bounded(xr, bound) and bounded(yr, bound), "radix 2")
                px = (xr[:, s:]*u - yr[:, s:]*v) >> 30
                py = (yr[:, s:]*u + xr[:, s:]*v) >> 30
                xr[:, s:] = (xr[:, :s] - px) >> 1
                yr[:, s:] = (yr[:, :s] - py) >> 1
                xr[:, :s] = (xr[:, :s] + px) >> 1
                yr[:, :s] = (yr[:, :s] + py) >> 1
            check(bounded(x, bound) and bounded(y, bound), "odd radix")
            xx = np.zeros_like(x)
            yy = np.zeros_like(y)
            for a in range(m):
                indices = (a*np.arange(B)) % B
                u, v = cosine[indices], minus_sine[indices]
                px = np.tile(x[:, a*n:(a+1)*n], (1, m))
                py = np.tile(y[:, a*n:(a+1)*n], (1, m))
                xx += (px*u - py*v) >> 30
                yy += (py*u + px*v) >> 30
            x, y = xx//m, yy//m
        # Evenness gives a real exact result.
        check(bounded(y, err), "imaginary residue")
        out = (x+4) >> 3
        check(bounded(out, 31*P//10), "transformed range")
        return out

    return transform


def intervals(B, cosine, nodes, ids):
    transform = mixed_transform(B, cosine)
    score = np.zeros((B, B), dtype=np.int64)
    radius = np.zeros_like(score)
    b = 31*P//10
    check(2*ORDER*b*b < LIMIT, "product range")
    check(ORDER*RADIUS*(4*b+2*RADIUS) < LIMIT, "radius range")
    for j in range(ORDER):
        values = []
        for _, _, q, h, _ in nodes:
            row = []
            for k in range(3):
                num = 2*A*(q-A)**j*(h+SHIFT)**k
                den = (q+A)**(j+1)*T**k
                check(abs(num) <= 3*den, "transform input")
                row.append(D*num//den)
            values.append(row)
        table = np.array(values, dtype=np.int64)
        u, v, w = [transform(table[:, k][ids]) for k in range(3)]
        score += u*w + v*v
        radius += RADIUS*(abs(u)+abs(w)+2*abs(v)+2*RADIUS)

    den = 8*P*P
    tail = ceil(den*9*Q(11, 20)**(2*ORDER))
    lo, hi = None, None
    delta = mass = sq = 0
    for i, (v, r) in enumerate(zip(score.ravel().tolist(), radius.ravel().tolist())):
        a, e = 5*v, 5*r+tail
        if i == 0:
            lo, hi = a-e, a+e
        else:
            delta = max(delta, e-a)
            mass += max(0, e-a)
            sq += (abs(a)+e)**2
    return Q(lo, den), Q(hi, den), Q(delta, den), Q(mass, den), Q(sq, den*den)


def trial(nodes, B, tail):
    left = 7*B*B//16
    e = 0
    for y, mult, *_ in nodes:
        e += min(left, mult)*(y+8)
        left -= min(left, mult)
        if not left:
            break
    check(not left and e < 0, "trial occupancy")
    k = Q(2*e, B*B*S)
    return k*(1-Q(5, B*B)) if tail else k


def scalar_checks(nodes, B, side, threshold, f):
    tail = side != B
    if tail:
        check(side >= 2*B, "kernel size")
        check(Q(314, 100)**2/2 - Q(22, 7)**4/(24*B*B) > 5-Q(1, 12),
              "kernel harmonic")
    c = 1-Q(5, B*B) if tail else Q(1)
    eps = Q(8, S) + (Q(1, 3*B*B) if tail else 0)
    var = Q(80, B*B) if tail else 0
    t = Q(threshold, 510)
    check(0 < t <= 1, "target interval")
    kl = ku = 0
    costs = [0]*5
    for y, mult, qi, hi, ri in nodes:
        q, h, r = Q(qi, T), Q(hi, T), Q(ri, T)
        k = 2*(h+U0/4)**2/q
        kl += mult*(REPORT*k // 1)
        ku += mult*ceil(REPORT*k)
        b = 1 + 2*h/U0
        a = q+1 + b*c*Q(y, S)
        l, w = -h/8, f*r
        error = 2*(abs(a)+abs(l)+abs(w))*b*eps + b*b*(var+eps*eps)
        # Direct product in the Bernstein basis, avoiding conversion from
        # a rounded power polynomial. The quadratic controls are a, e, g.
        e, g = a+l*t/2, a+l*t+w*t*t
        square = (a*a, a*e, (a*g+2*e*e)/3, e*g, g*g)
        other = f*t*t*(r*r/2+(NU-1)*r+abs(r)/(side*side))
        for j in range(5):
            z = (square[j]+error)/(4*q) + Q(j*(j-1), 12)*other
            costs[j] += mult*ceil(REPORT*z)
    div = REPORT*B*B
    kl, ku = Q(kl, div), Q(ku, div)
    kt = trial(nodes, B, tail)
    base = 1 - NU - kt/2 + (0 if tail else Q(1, 2*B*B))
    last = ku*NU*(1-NU)*t*t/2
    controls = [base-Q(costs[j], div)-Q(j*(j-1), 12)*last for j in range(5)]
    return kt, kl, ku, controls


def main():
    print("All bounds use units of 1e-15, rounded outward.")
    for B, side, threshold, f_int, claimed in CASES:
        print("Grid", B, "tail" if side > B else "direct", "L", side,
              "target", Q(threshold, 1000), flush=True)
        c, cosine = cosines(B)
        ids, nodes = witness(c)
        f = Q(f_int, T)
        kt, kl, ku, controls = scalar_checks(nodes, B, side, threshold, f)
        lo, hi, delta, mass, sq = intervals(B, cosine, nodes, ids)
        d = kl-hi-delta
        check(d > 0 and ku >= lo, "covariance denominator")
        coef = d**3/(d*d+sq+2*delta*(ku-lo+mass))
        report("Trial upper", kt, True)
        report("K star lower", kl)
        report("K star upper", ku, True)
        report("Mean lower", lo)
        report("Mean upper", hi, True)
        report("Negative maximum upper", delta, True)
        report("Negative mass upper", mass, True)
        report("Variance upper", sq, True)
        report("Covariance coefficient lower", coef)
        check(coef >= f > 0, "covariance coefficient")
        for j, x in enumerate(controls):
            report(f"Bernstein {j} lower", x)
        check(min(controls)*REPORT >= claimed > 0, "margin comparison")
        print("PASS at claimed coefficient", f, "and margin floor", claimed,
              flush=True)
    print("PASS all three arithmetic spot checks.")


if __name__ == "__main__":
    main()
