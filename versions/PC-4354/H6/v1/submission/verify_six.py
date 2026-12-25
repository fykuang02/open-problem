"""Exact six-orbital certificate for the spectral version of PC-4354 H6.

verify(z, bound) checks sum_j z[j] O[j] < bound I, with integer inputs.
Order of observables: K, P, Q, R, B, Delta, M, S, L. This module has no
third-party dependencies. All arithmetic, including elimination, uses integers.
"""
from functools import lru_cache


# The one-spin basis has the central site a=0, four neighbors 1..4,
# and the normalized second shell d=5. Each matrix is a sparse dictionary
# (output occupation mask, input mask) -> integer.
MASKS = range(64)
A, D = 0, 5
NEIGHBORS = range(1, 5)
I = {(i, i): 1 for i in MASKS}


def combine(*terms):
    result = {}
    for c, matrix in terms:
        for key, value in matrix.items():
            result[key] = result.get(key, 0) + c * value
    return {key: v for key, v in result.items() if v}


def product(left, right):
    result = {}
    for (i, j), x in left.items():
        for (k, l), y in right.items():
            if j == k:
                result[i, l] = result.get((i, l), 0) + x * y
    return {key: v for key, v in result.items() if v}


@lru_cache(maxsize=None)
def hop(i, j):
    """c_i^dagger c_j in increasing orbital order, including the CAR sign."""
    result = {}
    for mask in MASKS:
        if mask & (1 << j):
            middle = mask ^ (1 << j)
            if middle & (1 << i):
                continue
            swaps = (mask & ((1 << j) - 1)).bit_count()
            swaps += (middle & ((1 << i) - 1)).bit_count()
            result[middle | (1 << i), mask] = (-1) ** swaps
    return result


def parity(i):
    return combine((1, I), (-2, hop(i, i)))


def bond(i, j):
    return combine((1, hop(i, j)), (1, hop(j, i)))


def shell(i):
    # After similarity S^{-1} O S with S=(sqrt(20))^{N_d}, the matrix
    # sqrt(20) B(i,d) has these integer coefficients.
    return combine((20, hop(i, D)), (1, hop(D, i)))


def residual_terms(z, bound):
    """Tensor terms for 8 S^{-1} (bound I - z.O) S.

    Each factor conserves its spin count, so all factors are even. Up-spin
    and down-spin factors thus act by the ordinary tensor product.
    """
    k, p, q, r, b, delta, m, s, ell = z
    terms = [(8 * bound, I, I)]

    def subtract(c, left, right):
        terms.append((-c, left, right))

    def both(c, left, right=I):
        subtract(c, left, right)
        subtract(c, right, left)

    qa = parity(A)
    v = combine(*[(1, bond(A, x)) for x in NEIGHBORS])  # 2 B(a,v)
    j = combine(*[(1, hop(x, A)) for x in NEIGHBORS],
                *[(-1, hop(A, x)) for x in NEIGHBORS])   # 2 J
    nv = combine(*[(1, hop(x, y)) for x in NEIGHBORS for y in NEIGHBORS])  # 4 n_v
    g = combine(*[(1, shell(x)) for x in NEIGHBORS])  # 2 sqrt(20) B(v,d)

    both(4 * k, v)
    for x in NEIGHBORS:
        bx = bond(A, x)
        qx = parity(x)
        qq = product(qa, qx)
        both(4 * p, bx, qq)
        both(r, qq)
        subtract(-4 * r, bx, bx)
        subtract(-2 * delta, qx, qx)

    subtract(8 * (q + delta - 4 * m), qa, qa)
    both(8 * b, product(v, v))
    subtract(16 * b, v, v)
    both(4 * m, shell(A), qa)
    both(16 * s, v)
    both(4 * s, g)
    bracket = combine((8, hop(A, A)), (-2, nv), (1, shell(A)))
    both(-4 * ell, bracket, qa)  # n_a - 1/2 = -Q_a/2
    subtract(16 * ell, j, j)
    return terms


def blocks(terms):
    """Construct the symmetric congruence by multiplying rows by S^2."""
    states = [[x for x in MASKS if x.bit_count() == n] for n in range(7)]
    for ni, up in enumerate(states):
        for nj, down in enumerate(states):
            labels = [(x, y) for x in up for y in down]
            index = {label: i for i, label in enumerate(labels)}
            matrix = [[0] * len(labels) for _ in labels]
            for coeff, left, right in terms:
                if not coeff:
                    continue
                xs = [(i, j, x) for (i, j), x in left.items() if i.bit_count() == ni]
                ys = [(k, l, y) for (k, l), y in right.items() if k.bit_count() == nj]
                for i, j, x in xs:
                    for k, l, y in ys:
                        matrix[index[i, k]][index[j, l]] += coeff * x * y
            for i, (x, y) in enumerate(labels):
                scale = 20 ** ((x >> D) + (y >> D))
                matrix[i] = [scale * v for v in matrix[i]]
                for j in range(i):
                    if matrix[i][j] != matrix[j][i]:
                        raise ArithmeticError("Congruence is not symmetric.")
            yield (ni, nj), matrix


def check_block(matrix, sector):
    """Test positive definiteness by downward-bounded Schur complements.

    At each step the new integer matrix differs from the exact Schur
    complement of the current matrix by E - n I, where n is the trailing
    dimension. E is symmetric and 0 <= E_ij < 1 for every entry. Hence
    n I - E is positive definite by strict diagonal dominance for n > 0.
    A positive pivot and a positive lower bound on the Schur complement
    imply positivity of the original matrix. The initial integer scaling
    reduces the relative cost of rounding. Only the lower triangle is used.
    """
    a = [[v * 10**10 for v in row[:i + 1]] for i, row in enumerate(matrix)]
    for k, line in enumerate(a):
        pivot = line[k]
        if pivot <= 0:
            raise ArithmeticError(f"Nonpositive pivot in sector {sector}, index {k}")
        n = len(a) - k - 1
        active = []
        for i in range(k + 1, len(a)):
            row = a[i]
            x = row[k]
            if x:
                active.append((i, x))
                for j, y in active:
                    row[j] -= x * y // pivot
            row[i] -= n


def verify(z, bound):
    if len(z) != 9 or not all(type(v) is int for v in [*z, bound]):
        raise ValueError("Expected nine integer coefficients and one integer bound.")
    count = dimension = 0
    for sector, matrix in blocks(residual_terms(z, bound)):
        check_block(matrix, sector)
        count += 1
        dimension += len(matrix)
    if (count, dimension) != (49, 4096):
        raise ArithmeticError("Incomplete spin sectors.")
    print(f"Six-orbital certificate passed in all {count} spin sectors ({dimension} pivots).")
    return True


if __name__ == "__main__":
    from verify_envelope import Z, BOUND
    verify(Z, BOUND)
