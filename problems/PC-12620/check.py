"""Enumerate all conditional register words in small dimensions."""
from itertools import product
from collections import Counter
from fractions import Fraction as F

for n in (1, 2, 3):
    d = 2**n
    def shift(a):
        x, z = a
        return ((2*x) % d + (2*z)//d, (2*z) % d + (2*x)//d)
    for L in range(1, 2*n+4):
        def label(word):
            x = z = 0
            for bit in word:
                x, z = shift((x, z ^ bit))
            return x, z
        counts = Counter(map(label, product((0, 1), repeat=L)))
        N, q = 2**L, min(2**L, d*d)
        assert len(counts) == q and set(counts.values()) == {N//q}
        aliases = sum(r*(r-1) for r in counts.values())
        assert aliases == N*(N//q-1)
        if L >= 2*n:
            # Averaged fourth power for a Haar quadratic form with equal +/- multiplicities.
            moment = F(3, (d+1)*(d+3))
            mass = F(aliases, N*(N-1))
            print("n", n, "L", L, "alias fraction", mass, "E M4", d*d*(mass+(1-mass)*moment))
