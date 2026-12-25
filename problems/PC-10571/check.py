"""Parity-table geometry, with noisy completely positive qubit tests."""
import numpy as np
from itertools import product

I = np.eye(3)
A = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
B = np.array([[1., 0., 0.], [0., 0., -1.], [0., 1., 0.]])
S = dict(A=A, B=B)
prefix = ["BA", "BBB", "", "BBBA", "B", "BB"]
suffix = ["AB", "B", ""]
middle = ["", "A", "B", "AA", "BB"]


def compose(word, gates):
    R = I
    for x in word:
        R = gates[x] @ R
    return R


def bounds(d):
    e = 6*d/(1-3*d)
    b = 2*e+e**2
    a = b/(1-b)
    l = np.sqrt(1-2*d-a)
    h = np.sqrt(1+a)
    r = max(h-1, 1-l)
    return (h*e+2*r)/l, r+2*np.sqrt(3)*d*h/(1-3*d), (3*d+r)/l


z = I[2]
for i, p in enumerate(prefix):
    np.testing.assert_array_equal(compose(p, S)@z, (1 if i < 3 else -1)*I[i % 3])
for i, q in enumerate(suffix):
    np.testing.assert_array_equal(z@compose(q, S), I[i])
labels = [p+m+q for p,m,q in product(prefix, middle, suffix)]
print("Table labels / distinct words / maximal length:",
      len(labels), len(set(labels)), max(map(len, labels)))
assert [z@compose(w, S)@z for w in ("BA", "AB", "BAAB", "ABAB")] == [0, 0, 1, 0]
print("Raw order means [0, 0], analyzed means [1, 0].")
for d in (1e-4, .001, .005):
    print("delta", d, "gate / state / effect vector",
          " ".join("%.7f" % x for x in bounds(d)))

rng = np.random.default_rng(10571)


def frame():
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    Q[:, 0] *= rng.choice((-1, 1))
    return Q


def near():
    Q = frame()
    a = .0002*rng.normal()
    c, s = np.cos(a), np.sin(a)
    return Q @ np.array([[c, s, 0.], [-s, c, 0.], [0., 0., 1.]]) @ Q.T


def op(M):
    return np.linalg.norm(M, 2)


count = 0
for _ in range(90):
    O = frame()
    # Convex combinations of unitaries and replacement channels.
    gates = {}
    for x in S:
        weight = rng.uniform(0, .0002)
        gates[x] = ((1-weight)*near()@O@S[x]@O.T, weight*frame()[:, 0])

    def evolve(w, r):
        for x in w:
            M, t = gates[x]
            r = M@r+t
        return r

    p0 = .9999*near()@O@z
    v0 = .9999*near()@O@z

    def read(w, r):
        return .00007+v0@evolve(w, r)

    d = max(abs(read(w, p0)-z@compose(w, S)@z) for w in labels)
    assert d < .005
    gate, prep, meas = bounds(d)
    R = np.column_stack([(evolve(p, p0)-evolve(q, p0))/2
                         for p, q in zip(prefix[:3], prefix[3:])])
    L, _, Rt = np.linalg.svd(R)
    U = L@Rt
    for x, (M, t) in gates.items():
        assert op(M-U@S[x]@U.T) <= gate
        assert op(t) <= gate
    for p in prefix:
        assert op(evolve(p, p0)-U@compose(p, S)@z) <= prep
    for i, w in enumerate(suffix):
        offset = read(w, np.zeros(3))
        v = np.array([read(w, u)-offset for u in I])
        assert abs(offset) <= d
        assert op(v-U[:, i]) <= meas
    count += 1
print("Noisy gate-set checks passed:", count)
