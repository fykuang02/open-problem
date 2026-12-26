from itertools import product
from math import pi, tan, sqrt

# All binary labelings on a 2 by 2 by 4 box, modulo complement.
base = [(0, 1), (2, 3), (0, 2), (1, 3)]
worst = 0
for code in range(1 << 15):
    s = lambda x, z: (code >> (x + 4*z)) & 1
    vertical = sum(s(x, z) != s(x, z+1) for x, z in product(range(4), range(3)))
    run_count = top = 0
    for x, y in base:
        cut = [s(x, z) != s(y, z) for z in range(4)]
        top += cut[3]
        for z in range(4):
            if cut[z] and (z == 3 or not cut[z+1]):
                run_count += 1
                if z < 3:
                    assert s(x, z) != s(x, z+1) or s(y, z) != s(y, z+1)
    assert run_count <= top + 2*vertical
    worst = max(worst, run_count)
print("binary cuts tested", 1 << 15, "maximum runs", worst)
count = 0
for i in range(1, 99):
    for j in range(1, 100-i):
        k = 100-i-j
        a, b, c = [1/tan(pi*u/100) for u in (i, j, k)]
        tr = a+b+2*c
        det = (a+c)*(b+c)-c*c
        assert abs(det-1) < 1e-9 and tr > 0
        small = 2*det/(tr+sqrt(max(0, tr*tr-4*det)))
        assert small >= min(i, j, k)/200
        count += 1
print("interior curvature tests", count)
