"""Fixed h=2. Rational chains tuned to the maximizing charged energy."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from runpy import run_path

tools = run_path(str(Path(__file__).with_name("verify_chain.py")))
power_bounds, display = tools["power_bounds"], tools["display"]
if not __debug__:
    raise SystemExit("Assertions must be enabled.")


def constant(D):
    # Certified bisection for C exp(1+C) = D-1, D=2 or 8.
    lo, hi = F(0), F(2)
    assert 2 * (1 + 3) > D - 1 > 0
    for _ in range(74):
        m = (lo + hi) / 2
        x = 1 + m
        term = total = F(1)
        for i in range(1, 45):
            term *= x / i
            total += term
        # Bound the exponential tail from degree 45 by a geometric series.
        upper = total + term * (x / 45) / (1 - x / 46)
        if m * upper < D - 1:
            lo = m
        else:
            assert m * total > D - 1
            hi = m
    return lo, hi


def label_entry(S, A, i, j, D, same):
    # D times a row transition to one prescribed label.
    x, y = S[i][j]
    l, u = A[i][j]
    if same:
        return x + (D-1)*l, y + (D-1)*u
    return max(0, x-u), y-l


def certify(D, n, C):
    m = isqrt(n)
    assert m*m == n
    a, z = 1-F(3, 8*m), F(1, 64*n)
    b = a*z
    assert a*(1+F(1, 8*m))**2 < 1
    # Take an integer period using the certified lower endpoint for C.
    M = (1 + C[0]) // (a*z**n)
    eta = F(1, M*M)
    I = range(n+1)
    pi = [(1-z)*z**i/(1-z**(n+1)) for i in I]
    K = [[a*(j == max(i-1, 0)) + b*(j == min(i+1, n)) +
          (1-a-b)*(i == j) for j in I] for i in I]
    S = [[(1-eta)*K[i][j]+eta*pi[j] for j in I] for i in I]
    A = [[(1-eta)*K[i][j]*(max(i, j)<n) for j in I] for i in I]
    H = sum(S[i][j]*S[j][i] for i in I for j in I)
    assert 1 < H < F(3, 2)
    s = 2*n
    short = power_bounds(S, s, M), power_bounds(A, s, M)
    long = power_bounds(S, M-s), power_bounds(A, M-s)
    whole = power_bounds(S, M), power_bounds(A, M)
    Z = [sum(label_entry(*whole, i, i, D, True)[j] for i in I) for j in (0, 1)]
    assert 1 < Z[0] <= Z[1] <= D*H
    # Level i and label gamma at time zero, level j at time s.
    # Sum over the D possible starting labels, then split on label agreement.
    low = high = F(0)
    for i in I:
        for j in I:
            for same in (True, False):
                l, u = label_entry(*short, i, j, D, same)
                x, y = label_entry(*long, j, i, D, same)
                assert 0 <= l <= u and 0 <= x <= y
                delta = x/Z[1]-pi[i], y/Z[0]-pi[i]
                mult = F(1 if same else D-1, D)
                low += mult*l*max(0, delta[0], -delta[1])
                high += mult*u*max(-delta[0], delta[1])
                if same and i == j == 0:
                    assert delta[0] > 0
                    event = l*delta[0]/D, u*delta[1]/D
                else:
                    assert delta[1] < 0
    assert event[0] <= high/2 and 0 < low <= high
    scale = F(M, 2*n+s)
    return display((scale*event[0], scale*event[1])), display((scale*low/2, scale*high/2))


if __name__ == "__main__":
    print("h=2, s=2n. Columns give n, M*(W(E)-V(E))/(2n+s), M*d_s/(2n+s)")
    for D in (2, 8):
        C = constant(D)
        print(f"D={D}  C_D in {display(C)}")
        for n in (4, 9, 16):
            print(n, *certify(D, n, C), flush=True)
    print("The same-label event at level zero attains TV in all six tests.")
