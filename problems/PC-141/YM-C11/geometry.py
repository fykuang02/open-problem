"""Enumerate the deleted faces and all mixed terms in the spectator loop."""

from collections import Counter, defaultdict
from itertools import permutations

from upper import faces, move, walk, ZERO


def check():
    # Directed axes are encoded 0..3, reverse by xor 4. 3 is time.
    for L in [3, 4, 5, 6, 7, 8, None]:

        def reduce(pt):
            return pt if L is None else tuple(z % L for z in pt)

        def boundary(path):
            return [(reduce(p), a) for p, a in walk(path, ZERO)]

        def touching(e):
            return {(a, b, reduce(p)) for a, b, p in faces(e)}

        def face_key(pt, axis, other):
            return (min(axis, other), max(axis, other), reduce(pt))

        def time_face(pt, d):
            if d >= 4:
                pt = move(pt, d % 4, -1)
            return face_key(pt, d % 4, 3)

        plaq = boundary([0, 1, 4, 5])
        assert sorted(Counter(f for e in plaq for f in touching(e)).values()) == [
            1
        ] * 20 + [4]
        cases = 0
        for omit, b, c in permutations((1, 2, 5, 6), 3):
            # From O to O' by a time link, then along the upper staple to P',
            # down to P and back to O along the lower staple.
            path = [3, b, 0, b ^ 4, 7, c, 4, c ^ 4]
            w = [15, 7, 10, 7, 15, 7, 10, 7]
            deleted = {
                time_face(ZERO, 0),
                time_face(ZERO, omit),
                time_face(move(ZERO, 0, 1), omit),
            }
            ee = boundary(path)
            assert len(set(ee)) == 8 and len(deleted) == 3
            touched = defaultdict(list)
            for i, e in enumerate(ee):
                ff = touching(e)
                assert len(ff) == 6
                for face in ff - deleted:
                    touched[face].append(i)
            arcs = sorted(tuple(x) for x in touched.values() if len(x) > 1)
            assert arcs == [(0, 1), (0, 7), (1, 2, 3), (3, 4), (4, 5), (5, 6, 7)]
            assert Counter(w[x[0]] for x in touched.values() if len(x) == 1) == {
                15: 4,
                7: 16,
                10: 10,
            }
            assert sum(sum(w[i] for i in x) ** 2 for x in touched.values()) == 5772
            assert 2 * w[0] * w[-1] == 210 and sum(w) == 78
            cases += 1
        assert cases == 24
    print("All 24 spectator configurations passed at L=3,...,8 and on the lift.")


if __name__ == "__main__":
    check()
