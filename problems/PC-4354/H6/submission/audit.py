"""Independent exact reconstruction using spin tensor products and exterior powers.

A scalar is stored as four integer coefficients of 1, sqrt(3), sqrt(5), sqrt(15).
The comparison with verify_star.residual() is made before any rounding.
Python 3.10+ and the standard library suffice.
"""
from math import pi
from verify_star import residual

# One spin. Store the 16 by 16 matrices sparsely, using (row, column) keys.
identity = {(n, n): 1 for n in range(16)}


def combine(*pairs):
    out = {}
    for factor, matrix in pairs:
        for key, val in matrix.items():
            out[key] = out.get(key, 0) + factor * val
    return {k: v for k, v in out.items() if v}


def unit(i, j):
    """Lift |i><j| to the exterior algebra by replacing j with i in a wedge."""
    m = {}
    for mask in range(16):
        occ = [bit for bit in range(4) if (mask >> bit) & 1]
        if j not in occ or (i != j and i in occ):
            continue
        occ[occ.index(j)] = i
        inversions = sum(u > v for t, v in enumerate(occ) for u in occ[:t])
        m[sum(2**bit for bit in occ), mask] = (-1)**inversions
    return m


def hop(i, j, sign=1):
    return combine((1, unit(i, j)), (sign, unit(j, i)))


def reconstruct():
    # Build the unscaled Hermitian residual, multiplied by 400, directly.
    out = {}

    def tensor(c, rad, up, down):
        for (i, j), u in up.items():
            for (k, l), d in down.items():
                entry = out.setdefault((16*k+i, 16*l+j), [0]*4)
                entry[rad] += c*u*d

    def spins(c, rad, left, right=identity):
        tensor(c, rad, left, right)
        tensor(c, rad, right, left)

    a, x, y, d = range(4)
    na, nx, ny = (unit(i, i) for i in (a, x, y))
    mask = {(i, i): (-1)**((i & 3).bit_count()) for i in range(16)}
    charge = combine((2, na), (-1, identity))
    tensor(380, 0, identity, identity)
    # K_i and sqrt(20) G_i
    spins(-80, 0, hop(a, x))
    spins(-80, 1, hop(a, y))
    spins(-18, 2, hop(x, d))
    spins(-18, 3, hop(y, d))
    # P_ij and L_i, using 4 n_v = n_x + 3 n_y + sqrt(3) B(x,y).
    spins(-48, 0, hop(a, x), mask)
    spins(3, 0, combine((8, na), (-2, nx), (-6, ny)), charge)
    spins(-6, 1, hop(x, y), charge)
    spins(6, 2, hop(a, d), charge)
    jx, jy = hop(x, a, -1), hop(y, a, -1)
    tensor(12, 0, jx, jx)
    tensor(36, 0, jy, jy)
    spins(12, 1, jx, jy)
    return out


def scaled_basis(n):
    # S_0[n,n] = multiplier * radical[rad], with sqrt(20)=2 sqrt(5).
    ny = (n & 0x44).bit_count()
    nd = (n & 0x88).bit_count()
    return 3**(ny//2) * 2**nd * 5**(nd//2), ny % 2 + 2*(nd % 2)


def compare():
    other = reconstruct()
    matrix = residual()
    square = [1, 3, 5, 15]
    for i in range(256):
        a, r = scaled_basis(i)
        for j in range(256):
            b, s = scaled_basis(j)
            # Check S_0 times the integer matrix equals (380 I - 400 M) times S_0.
            lhs = [0]*4
            lhs[r] = a * matrix[i][j]
            rhs = [0]*4
            for k, c in enumerate(other.get((i, j), [0]*4)):
                rhs[k ^ s] = c*b*square[k & s]
            if lhs != rhs:
                raise ValueError(f"Entry ({i}, {j}) differs: {lhs} vs {rhs}")
    print("All 65536 entries agree exactly with the independent exterior-power construction.")


if __name__ == "__main__":
    compare()
    print("Rounded values for orientation only")
    print("Radial coefficient at U=8", 19/20 + 32/(5*pi**2))
    print("Sufficient coefficient for T=0.25", 4/pi)
    print("Angular parameter upper bound", 35/(16*pi**2))
    for label, kappa in [("All U", 16/pi**2), ("U=8", 8/5)]:
        print(label, "threshold", pi*kappa/16)
        for temp in (0.35, 0.25):
            print("  T", temp, "exponent", 4*temp/(pi*kappa))
