"""Exact arithmetic tests of the critical renewal reductions. No tube data required."""
from fractions import Fraction as F
from math import comb
from itertools import product

if not __debug__:
    raise ValueError("enable assertions")


def weak_compositions():
    for k in range(2, 7):
        for parity in product(range(2), repeat=k):
            minimum = sum(parity)
            counts = [1] + [0] * 32
            for p in parity:
                counts = [sum(counts[j] for j in range(n-p, -1, -2))
                          for n in range(33)]
            for n, count in enumerate(counts):
                r = n-minimum
                exact = 0 if r < 0 or r % 2 else comb(r//2+k-1, k-1)
                assert count == exact
    print("Parity compositions verified for 2 through 6 renewal segments.")


def infinite_mean():
    # Return generating series 1-sqrt(1-y), y in units of two vertices.
    u = [F(comb(2*n, n), 4**n) for n in range(129)]
    f = [F(0)] + [u[n]/(2*n-1) for n in range(1, 129)]
    for n in range(1, 129):
        assert 1 - sum(f[1:n+1]) == u[n]
        assert sum(f[k]*u[n-k] for k in range(1, n+1)) == u[n]
    print("Infinite-mean first returns and tails verified through half-length 128.")


def two_states():
    # G=(t^2 I + t^3 swap)/2. Caps (t^2,t^3). One prime type.
    # H_1=t^2 I, H_2=t^2 I/(1-t^2). Scale coefficient n by 2^n.
    # y_j is the multiplicity-j column including the final cap.
    # extra collects H_2 y_0, so that one uncut composite can lead.
    z0 = [0, 0]
    history = []
    extra = [[0, 0], [0, 0]]
    m = F(5, 2)
    h1, h2 = F(1), F(1, 2)
    targets = [4/m, 4*h1/m**2, 2*(h1**2/m**3+h2/m**2)]
    assert targets == [F(8, 5), F(16, 25), F(36, 125)]
    print("Toy oriented amplitude targets:", *targets)
    for n in range(4097):
        left = history[-2] if n >= 2 else [z0]*3
        back = history[-3] if n >= 3 else [z0]*3
        even = n % 2
        extra[even] = [4*(extra[even][i]+left[0][i]) for i in range(2)]
        cols = [[2*left[j][i]+4*back[j][1-i] for i in range(2)]
                for j in range(3)]
        for i in range(2):
            if n == i+2:
                cols[0][i] += 2**n
            cols[1][i] += 4*left[0][i]
            cols[2][i] += 4*left[1][i]+extra[even][i]
        history.append(cols)
        if len(history) > 3:
            history.pop(0)
        ring = [4*left[j][0]+8*back[j][1] for j in range(3)]
        if n % 2:
            assert ring == [0]*3
        if n in (128, 1024, 4096):
            vals = [F(ring[j], (2**n)*n**j) for j in range(3)]
            print("n =", n, "ratios", *(f"{float(x):.8f}" for x in vals))
            assert all(abs(x-y) < F(8, n) for x,y in zip(vals, targets))
    print("Even-length normalization includes the composite term.")


if __name__ == "__main__":
    weak_compositions()
    infinite_mean()
    two_states()
