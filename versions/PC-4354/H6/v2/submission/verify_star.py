"""Check the four-orbital kinetic-energy certificate using only Python integers.

Run with python -B verify_star.py.  In the occupation basis, bits 0 through 3
are the spin-up modes a, x, y, d and bits 4 through 7 are the spin-down modes
in the same order.  The matrix being tested is diagonally similar to
400 * (19/20 I - M).  This removes all radicals and preserves each principal
minor.  No numerical eigenvalues or tolerances enter the test.
"""


DIM = 1 << 8


class Operator:
    """A sum of products of fermionic operators, in written order.

    Each signed integer labels a mode starting at 1. Positive signs denote
    creation and negative signs denote annihilation.
    """

    def __init__(self, terms):
        self.terms = terms

    def __add__(self, other):
        return Operator(self.terms + other.terms)

    def __sub__(self, other):
        return self + (-1) * other

    def __rmul__(self, scale):
        return Operator([(scale * c, word) for c, word in self.terms])

    def __matmul__(self, other):
        return Operator([(c * f, u + v) for c, u in self.terms for f, v in other.terms])

    def dagger(self):
        return Operator([(c, tuple(-k for k in reversed(w))) for c, w in self.terms])

    def matrix(self):
        out = [[0] * DIM for _ in range(DIM)]
        for column in range(DIM):
            for coefficient, word in self.terms:
                state = column
                for k in reversed(word):
                    bit = 1 << (abs(k) - 1)
                    if bool(state & bit) == (k > 0):
                        break  # Occupied at creation or empty at annihilation.
                    if (state & (bit - 1)).bit_count() % 2:
                        coefficient *= -1
                    state ^= bit
                else:
                    out[state][column] += coefficient
        return out


def annihilate(bit):
    return Operator([(1, (-bit - 1,))])


def residual():
    """Construct S^{-1} [380 I - 400 M] S, with S = sqrt(3)^N_y sqrt(20)^N_d."""
    identity = Operator([(1, ())])
    a, x, y, d = [[annihilate(m + 4 * s) for s in (0, 1)] for m in range(4)]
    na = [u.dagger() @ u for u in a]
    nx = [u.dagger() @ u for u in x]
    out = 380 * identity
    currents = []
    for s in (0, 1):
        A, X = a[s], x[s]
        # The two members of each pair are transformed separately, since
        # S is positive diagonal and its inverse differs from its adjoint.
        B, Bstar = X + 3 * y[s], X.dagger() + y[s].dagger()  # 2v and 2v*
        D, Dstar = 20 * d[s], d[s].dagger()                 # sqrt(20)d and its adjoint
        # Subtract 400 times (0.40 K + 0.045 sqrt(20) G + 0.06 P).
        out -= 80 * (A.dagger() @ B + Bstar @ A)
        out -= 9 * (Bstar @ D + Dstar @ B)
        hopping = A.dagger() @ X + X.dagger() @ A
        out -= 48 * hopping @ (identity - 2 * na[1-s]) @ (identity - 2 * nx[1-s])
        # Add 400 times 0.015 L. Each current stored below is twice j.
        term = 8 * na[s] - 2 * Bstar @ B + A.dagger() @ D + Dstar @ A
        out += 3 * term @ (2 * na[1-s] - identity)
        currents.append(Bstar @ A - A.dagger() @ B)
    out += 12 * currents[0] @ currents[1]
    return out.matrix()


def check_minors(block):
    """Bareiss elimination without row swaps gives the leading determinants."""
    n = len(block)
    previous = 1
    for k in range(n):
        pivot = block[k][k]
        if pivot <= 0:
            raise ArithmeticError(f"Nonpositive leading determinant of size {k + 1}")
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = pivot * block[i][j] - block[i][k] * block[k][j]
                block[i][j], remainder = divmod(numerator, previous)
                if remainder:
                    raise ArithmeticError("Bareiss division was inexact")
        previous = pivot
    return n


def main():
    matrix = residual()
    # S^2 has one factor of 3 per occupied y and 20 per occupied d.
    weights = [3 ** ((v & 0x44).bit_count()) * 20 ** ((v & 0x88).bit_count())
               for v in range(DIM)]
    sectors = {}
    for v in range(DIM):
        sector = ((v & 15).bit_count(), (v >> 4).bit_count())
        sectors.setdefault(sector, []).append(v)
        for u in range(v):
            if weights[u] * matrix[u][v] != weights[v] * matrix[v][u]:
                raise ArithmeticError("The original matrix is not symmetric")

    count = 0
    for indices in sectors.values():
        block = [[matrix[i][j] for j in indices] for i in indices]
        count += check_minors(block)
        for i in indices:
            for j in indices:
                matrix[i][j] = 0
    if count != DIM or any(any(row) for row in matrix):
        raise ArithmeticError("The sector blocks do not cover the entire operator")

    print(f"Checked {len(sectors)} spin sectors with {count} positive leading minors.")
    print("Sylvester's criterion gives M < (19/20) I on the full four-orbital space.")


if __name__ == "__main__":
    main()
