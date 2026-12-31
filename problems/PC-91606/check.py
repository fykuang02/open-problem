from fractions import Fraction as F

for m in range(1, 5):
    x = F(1, 4)
    for j in range(m - 1, 0, -1):
        x /= 2
    assert m - 1 + (4 - m) + 3 == 6
    assert x >= F(1, 32)
    for _ in range(3):
        assert x >= F(1, 64) > F(1, 128)
        x -= F(1, 128)
    print(f"start {m}: final right energy >= {x}")
for n in range(2, 1001):
    a, b = 3, F(3*n, 2) - 3
    inv = (a+b-1) / ((a-1)*2*n) if b else F(1, 2*n)
    assert inv == F(3*n-2, 8*n) < F(3, 8)
print("inverse moment identity checked for N = 2,...,1000")
