"""Check the periodic witness from Xiaotian Li (Peking University, @vxtL).

Source: https://github.com/OpenRSI-Foundation/physics-commons/issues/18031
This counts individual plaquettes and cubes, including those across the seams.
It does not search over matchings or determine a threshold for other sizes.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def verify(L):
    if L < 4 or L % 4:
        raise ValueError("The cell requires a positive multiple of four.")

    def step(p, axis):
        q = list(p)
        q[axis] = (q[axis] + 1) % L
        return tuple(q)

    # Each edge is stored by its start vertex and positive coordinate direction.
    starts = set()
    degree = Counter()
    for x, y, z in product(range(0, L, 2), range(0, L, 2), range(L)):
        i, j = (x % 4) // 2, (y % 4) // 2
        axis = 0 if i == 1 and z % 4 != 2 * j else 1
        for p in [(x, y, z), step((x, y, z), 1 - axis)]:
            starts.add((p, axis))
            degree.update((p, step(p, axis)))
    assert len(starts) == L**3 // 2
    assert all(degree[p] == 1 for p in product(range(L), repeat=3))

    # With a specified base, a plaquette has two candidate parallel pairs.
    # Similarly a unit cube has three candidate parallel quadruples.
    faces = [Counter() for _ in range(L)]
    cubes = [Counter() for _ in range(L)]
    for p in product(range(L), repeat=3):
        z = p[2]
        for a, b in combinations(range(3), 2):
            for u, v in [(a, b), (b, a)]:
                if (p, u) in starts and (step(p, v), u) in starts:
                    faces[z][u, v] += 1
        for u in range(3):
            a, b = [v for v in range(3) if v != u]
            corners = (p, step(p, a), step(p, b), step(step(p, a), b))
            if all((q, u) in starts for q in corners):
                cubes[z][u] += 1

    # Each z layer contains (L/4)^2 copies of its row of the cell table.
    for z in range(L):
        scale = (L // 4) ** 2
        expected = {(0, 1): 4 if z % 2 else 1, (0, 2): 2,
                    (1, 0): 2 if z % 2 else 5, (1, 2): 4}
        assert faces[z] == Counter({k: scale * n for k, n in expected.items()})
        assert cubes[z] == Counter({0: scale, 1: 2 * scale})
    f, c = sum(faces, Counter()), sum(cubes, Counter())
    n_parallel, n4 = f.total(), c.total()
    D, B = L**3 - n_parallel, L**3 // 2 - n4
    cells = (L // 4) ** 3
    assert (D, B) == (16 * cells, 20 * cells)
    assert 5 * D == 4 * B and B > 0
    print(f"L={L}  dimers={len(starts)}  faces(xy,xz,yx,yz)={tuple(f[k] for k in sorted(f))}"
          f"  cubes(x,y)={(c[0], c[1])}")
    print(f"  n_parallel={n_parallel}  n4={n4}  D={D}  B={B}  D/B={Fraction(D, B)}")


if __name__ == "__main__":
    for side in (4, 8, 12):
        verify(side)
