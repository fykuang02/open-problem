from fractions import Fraction as R
from math import comb

count = 0
for n in range(1, 65):
    for l in range(n + 1):
        q = l * (l + 1)

        def norm(m):
            s = sum(comb(k + l, l) * comb(m - k, l) for k in range(m - l + 1))
            assert s == comb(m + l + 1, 2 * l + 1)
            return s

        t = R(1)
        for m in (n, n + 1):
            z = R(m + 1 - l, m + 1) ** 2 * R(norm(m + 1), norm(m)) * R(m + 1, m + 2)
            assert z == 1 - R(q, (m + 1) * (m + 2))
            t *= z
        assert t == (1 - R(q, (n + 1) * (n + 2))) * (1 - R(q, (n + 2) * (n + 3)))
        assert R(q - 2 * R(n * (n + 2), 4), -2 * R(n * (n + 2), 4)) == 1 - R(
            2 * q, n * (n + 2)
        )
        count += 1
print("exact spin-label checks", count)
