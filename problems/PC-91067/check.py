"""Exact planar empty-circle test in skew unit coordinates."""
from fractions import Fraction as F
from itertools import combinations, product


def holes(c):
    # Empty-circle centers through the origin have two independent
    # equidistant neighbors among the eight nearest index shifts.
    points = list(product(range(-3, 4), repeat=2))

    def sq(p):
        i, j = p
        return i*i+2*c*i*j+j*j

    vertices = set()
    for p, q in combinations(product(range(-1, 2), repeat=2), 2):
        a, b = p[0]+c*p[1], p[1]+c*p[0]
        u, v = q[0]+c*q[1], q[1]+c*q[0]
        det = a*v-b*u
        if not det:
            continue
        x = (sq(p)*v-sq(q)*b)/(2*det)
        y = (sq(q)*a-sq(p)*u)/(2*det)
        d = [sq((x-i, y-j)) for i, j in points]
        if min(d) != sq((x, y)):
            continue
        hits = [t for t, r in zip(points, d) if r == min(d)]
        # Contact triples span in 3D iff their transverse differences span.
        assert any(i*l-j*k for (i, j), (k, l) in combinations(hits, 2))
        vertices.add((x % 1, y % 1, len(hits), min(d)))
    assert all(r == F(1, 2)/(1+c) for _, _, _, r in vertices)
    assert {z[2] for z in vertices} == ({4} if not c else {3})
    assert len(vertices) == (2 if c else 1)
    print('cos =', c, 'classes =', len(vertices), 'contacts =',
          max(z[2] for z in vertices), 'gap squared =', 1-next(iter(vertices))[3])


for cosine in (F(0), F(1, 100), F(1, 4), F(49, 100), F(1, 2)):
    holes(cosine)
