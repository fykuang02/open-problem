"""Exact tests of the dual normal form, cubic cancellation, and shift identity."""
from fractions import Fraction as Q


def H(a, n, k):
    if n < 0 or k < 0:
        return Q(0)
    if k == n:
        return -2*n*n/a
    if k == n-1:
        return n*(n-1-a)/a
    if k == n+1:
        return n*(n+1+a)/a
    return Q(0)


def build(a, m, K, row):
    h = (lambda n, k: H(a, k, n)) if row else (lambda n, k: H(a, n, k))
    sg = -1 if row else 1
    d = 2*m*m/a
    store = [{m: Q(1)}]
    for j in range(1, K+1):
        old, v = store[-1], {}
        for n in range(max(m-j, 0), m+j+1):
            num = sum(h(n, k)*val for k, val in old.items()) + (d+sg*(j-1))*old.get(n, 0)
            if n == m:
                assert num == 0
            elif num:
                v[n] = num/(n-m)
        v[m] = -sg*sum((h(m, k)*val for k, val in v.items()), Q(0))/j
        store.append(v)
    return store


def dot(a, b):
    return sum(q*b.get(n, 0) for n, q in a.items())


def main():
    K = 11
    tested, products = 0, 0
    for a in map(Q, ('1/7', '2/3', '1', '3/2', '2', '5/2', '3', '45/7')):
        rows, cols = [], []
        for m in range(7):
            rows.append(build(a, m, K, True))
            cols.append(build(a, m, K, False))
            assert all(col.get(0, 0) == 0 for col in cols[-1][1:])
            delta = H(a, m, m+1)*H(a, m+1, m)-H(a, m, m-1)*H(a, m-1, m)
            assert delta == (4*m**3-2*m*a*(1+a))/a**2
            assert rows[-1][1][m] == delta and cols[-1][1][m] == -delta
            tested += 1
        assert sum(cols[0][2].values()) == 1/a
        for m, row in enumerate(rows):
            for l, col in enumerate(cols):
                for k in range(K+1):
                    t = sum(dot(row[j], col[k-j]) for j in range(k+1))
                    assert t == int(k == 0 and m == l)
                    products += 1
    print("dual recurrences and cubic cancellations", tested, "order", K)
    print("formal inverse coefficients checked", products)
    # Finite-support probes. Avoid rounding by storing integer real/imaginary pairs.
    count = 0
    for s in range(1, 51):
        y = s*s+17
        V = [(n**2 % (s+5), (2*n+s) % 13) for n in range(1, s+1)]+[(0, 0)]
        Vdot = [(-y*n*im, y*n*re) for n, (re, im) in enumerate(V, 1)]
        F = sum(x*x+z*z for x, z in V)
        W = sum(x*u+z*v for (x, z), (u, v) in zip(V, V[1:]))
        D = sum((x-u)**2+(z-v)**2 for (x, z), (u, v) in zip(V, V[1:]))
        assert 2*W == 2*F - sum(t*t for t in V[0])-D
        I = sum(X*v-Z*u+x*U2-z*U1 for (x,z),(u,v),(X,Z),(U1,U2)
                in zip(V,V[1:],Vdot,Vdot[1:]))
        assert I == y*W
        count += 1
    print("exact adjacent-mode balance and phase probes", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
