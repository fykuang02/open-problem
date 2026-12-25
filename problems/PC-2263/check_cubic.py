"""Check the local identities (R7) and (R14) by full spin-half matrices.

The weights may be arbitrary with zero endpoints. We use three dyadic
examples, so every small matrix operation has exact binary entries.
Requires NumPy. Run python check_cubic.py.
"""

from functools import reduce
from itertools import combinations

import numpy as np


SPIN = (
    np.array([[0, 1], [1, 0]]) / 2,
    np.array([[0, -1j], [1j, 0]]) / 2,
    np.diag([0.5, -0.5]),
)


def check(g):
    n = len(g)

    def word(labels):
        return reduce(np.kron, [
            SPIN[labels[i]] if i in labels else np.eye(2) for i in range(n)
        ])

    def dot(x, y):
        return sum(word({x: k, y: k}) for k in range(3))

    def cross(x, y, a):
        b, c = (a + 1) % 3, (a + 2) % 3
        return word({x: b, y: c}) - word({x: c, y: b})

    hamiltonian = sum(dot(i, i + 1) for i in range(n - 1))
    for a in range(3):
        cubic = np.zeros_like(hamiltonian)
        quartic = np.zeros_like(hamiltonian)
        pair = np.zeros_like(hamiltonian)
        for x, y, z in combinations(range(n), 3):
            cubic += 0.5 * g[x] * g[y] * g[z] * (
                word({x: a}) @ dot(y, z) - dot(x, y) @ word({z: a})
            )

        for x in range(n - 1):
            if 1 <= x < n - 2:
                w = 0.5 * g[x] * g[x+1] * (g[x-1] + g[x+2])
                pair += 0.25 * w * cross(x, x+1, a)
            remaining = [i for i in range(n) if i not in (x, x+1)]
            for y, z in combinations(remaining, 2):
                coeff = (g[x+1] - g[x]) * g[y] * g[z]
                if coeff == 0:
                    continue
                first, second, third = sorted([x, y, z])

                def slot(k, d):
                    if k == x:
                        return cross(x, x+1, d)
                    return word({k: d})

                quartic += 0.5 * coeff * sum(
                    slot(first, a) @ slot(second, k) @ slot(third, k)
                    - slot(first, k) @ slot(second, k) @ slot(third, a)
                    for k in range(3)
                )

        for x in range(1, n-1):
            for y in range(x+2, n-1):
                delta = (g[y+1] - g[y-1]) - (g[x+1] - g[x-1])
                pair += 0.125 * g[x] * g[y] * delta * cross(x, y, a)

        derivative = 1j * (hamiltonian @ cubic - cubic @ hamiltonian)
        error = np.max(np.abs(derivative - pair - quartic))
        print(f"(R7) sites={n} axis={a+1} max_abs_error={error:g}")
        assert error == 0

        # A separate ordered cubic gives (R14).
        def vector_product(left, right, k):
            b, c = (k+1) % 3, (k+2) % 3
            return left(b) @ right(c) - left(c) @ right(b)

        def spin(i):
            return lambda k: word({i: k})

        def current(i):
            return lambda k: cross(i, i+1, k)

        def product(left, right):
            return lambda k: vector_product(left, right, k)

        sparse = np.zeros_like(hamiltonian)
        check_rhs = np.zeros_like(hamiltonian)
        for x in range(n-2):
            prev = g[x-1] if x > 0 else 0
            coeff = prev*g[x+1] - 0.5*g[x]*g[x+2]
            check_rhs -= coeff * current(x)(a)
            for y in range(x+2, n-1):
                coeff = g[x] * g[y] * (2 if y == x+2 else 1)
                sparse += coeff * vector_product(current(x), spin(y), a)
                check_rhs += 0.5*(g[x]-prev)*g[y]*cross(x, y, a)
                check_rhs += g[x]*(g[y+1]-g[y]) * vector_product(
                    current(x), current(y), a
                )
                if coeff:
                    check_rhs += coeff * vector_product(
                        product(current(x-1), spin(x+1)), spin(y), a
                    )
                    if y >= x+3:
                        check_rhs -= coeff * vector_product(
                            product(spin(x), current(x+1)), spin(y), a
                        )
                    else:
                        check_rhs -= g[x]*g[x+2]*vector_product(
                            current(x), current(x+2), a
                        )
        derivative = 1j * (hamiltonian @ sparse - sparse @ hamiltonian)
        error = np.max(np.abs(derivative - check_rhs))
        print(f"(R14) sites={n} axis={a+1} max_abs_error={error:g}")
        assert error == 0



if __name__ == "__main__":
    check([0, 2, 3, -2, 0])
    check([0, 1, 1, 1, 0, 0])
    check([0, 4, 2, 2, 4, 2, 0])
