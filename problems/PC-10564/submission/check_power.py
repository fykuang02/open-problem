"""Exact rational certificate for the power-law time window. Standard library only."""
from fractions import Fraction as F


N = 384
B = 10**12


def approx_log(z):
    """Lower bound on log(z), for 1 <= z <= 2, with error < 2e-21."""
    t = (z - 1) / (z + 1)
    return 2 * sum(t**j / j for j in range(1, 41, 2))


def log_table():
    # Range reduction uses at most eight multiples of log(2).
    t = F(1, 3)
    err = 2 * t**41 / (41 * (1 - t*t))
    if not (9 * B * err < 1 and N < 512):
        raise ArithmeticError("Insufficient log accuracy")
    log2 = approx_log(F(2))
    values = [0]
    for n in range(1, N + 1):
        j = n.bit_length() - 1
        y = B * (j * log2 + approx_log(F(n, 2**j)))
        values.append(y // 1)  # 0 <= B log(n) - values[n] < 2
    return values


def coefficient(a, d, log):
    # Approximate B times the real defect in the appendix.
    s = a + d
    r, t, u = log[a], log[d], log[s]
    numerator = (-6*a*s*(u-r) + 10*B*a*a*d - 3*a*d*r - 3*a*a*t
                 + 3*s*s*t - 3*d*s*u)
    return numerator // (6*a*a*d*s*s)


def verify():
    log = log_table()
    total = 0
    for s in range(2, N + 1):
        for a in range(1, s):
            x = coefficient(a, s-a, log)
            y = coefficient(s-a, a, log)
            total += (abs(x)+5)**2 + (abs(y)+5)**2 + (abs(x-y)+10)**2
    prefix = F(total, 8*B**2)
    # Use log(384)<6, zeta(2)<2.
    tail = F(3, 4) * (F(25, 9*N**2) + F(64, 3*N**3)*(36+4+F(2, 9)))
    cap = F(1404, 100000)
    if not prefix + tail < cap:
        raise ArithmeticError("Defect bound failed")
    print("Rational upper bounds on the defect coefficient")
    print("prefix", prefix)
    print("tail", tail)
    print("sum <", cap)
    for lam, v, cut in [(F(1, 10), 48, 1), (F(2), 15, F(1, 4))]:
        ratio = 3*lam**2/80 + 3*v*v*cap/F(314, 100)**4
        if not ratio < cut:
            raise ArithmeticError("Moment bound failed")
        print(f"lambda={lam}, v<={v}, squared frequency ratio < {ratio} < {cut}")


if __name__ == "__main__":
    verify()
