"""Finite-size checks for the XXZ domain-wall Hankel formulas.

Run with Python and mpmath. The geometric moments are summed exactly as
rational functions of the fugacity, without truncating the infinite grid.
The brickwork calculation uses no determinants and no backward-cone pruning.
These numerical comparisons test normalizations, not the asymptotic bounds.
"""

from math import comb, factorial, gcd, prod

import mpmath as mp


def brickwork(n, gamma, eta):
    """Vacuum matrix element of 2*n layers with epsilon = i*eta."""
    b = mp.sin(mp.j * eta) / mp.sin(gamma + mp.j * eta)
    c = mp.sin(gamma) / mp.sin(gamma + mp.j * eta)
    # Sites -2*n,...,2*n+1, with the initial wall on the bond (0,1).
    wall = (1 << (2 * n + 1)) - 1
    amplitudes = {wall: mp.mpc(1)}
    for layer in range(2 * n):
        for left in range(layer % 2, 4 * n + 1, 2):
            out = {}
            for state, value in amplitudes.items():
                if (state >> left) & 3 in (1, 2):
                    swapped = state ^ (3 << left)
                    out[state] = out.get(state, 0) + c * value
                    out[swapped] = out.get(swapped, 0) + b * value
                else:
                    out[state] = out.get(state, 0) + value
            amplitudes = out
    return amplitudes[wall]


def geometric(z, order):
    """Return sum_{m>=0} m^r z^m for r = 0,...,order, taking 0^0 = 1."""
    values = [1 / (1 - z)]
    for r in range(1, order + 1):
        values.append(z / (1 - z) * mp.fsum(
            comb(r, j) * values[j] for j in range(r)
        ))
    return values


def positive_grid(z, order, step=1):
    """Grid k=step,2*step,... with weights z^(k/step), excluding zero."""
    moments = geometric(z, order)
    moments[0] -= 1
    return [step**r * value for r, value in enumerate(moments)]


def residues(eta, order, q, weights):
    """Sum the progressions q*m+j, j=1,...,q-1, separately."""
    base = geometric(mp.exp(-2 * eta * q), order)
    moments = [mp.mpf(0)] * (order + 1)
    for j, weight in enumerate(weights, start=1):
        scale = mp.exp(-2 * eta * j) * weight
        for r in range(order + 1):
            moments[r] += scale * mp.fsum(
                comb(r, k) * j**(r-k) * q**k * base[k]
                for k in range(r + 1)
            )
    return moments


def normalized(n, eta, moments):
    matrix = mp.matrix([[moments[i + j] for j in range(n)] for i in range(n)])
    return ((2 * mp.sinh(eta))**(n * n) * mp.det(matrix)
            / prod(factorial(j)**2 for j in range(n)))


def uniform_value(n, eta, h):
    return (mp.exp(-h * eta * n)
            * (h * mp.sinh(eta) / mp.sinh(h * eta))**(n * n))


def run_case(n, p, q, eta):
    assert 0 < p < q and gcd(p, q) == 1
    gamma = mp.pi * p / q
    omega = mp.exp(2 * mp.j * gamma)
    z = mp.exp(-2 * eta)
    order = 2 * n - 2
    h = mp.mpf(q) / (q - 1)
    whole = positive_grid(z, order)
    rotated = positive_grid(z * omega, order)
    multiples = positive_grid(z**q, order, q)
    full_complex = normalized(n, eta, [a - b for a, b in zip(whole, rotated)])
    sparse_complex = normalized(n, eta, residues(
        eta, order, q, [1 - omega**j for j in range(1, q)]
    ))
    sparse_flat = normalized(n, eta, residues(eta, order, q, [h] * (q - 1)))
    by_deletion = normalized(n, eta, [h * (a - b) for a, b in zip(whole, multiples)])
    reference = normalized(n, eta, [h * a for a in positive_grid(z**h, order, h)])
    pairs = {
        "gates vs complex full grid": (brickwork(n, gamma, eta), full_complex),
        "complex full grid vs residues": (full_complex, sparse_complex),
        "full unit grid vs formula": (normalized(n, eta, whole), mp.exp(-n * eta)),
        "flat sparse residues vs deletion": (sparse_flat, by_deletion),
        "uniform h grid vs formula": (reference, uniform_value(n, eta, h)),
    }
    if q == 2:
        pairs["odd grid vs free point"] = (sparse_complex, mp.cosh(eta)**(-n * n))
    errors = {key: abs(x - y) / abs(y) for key, (x, y) in pairs.items()}
    return full_complex, errors


def main():
    mp.mp.dps = 90
    print("mpmath", mp.__version__, "decimal precision", mp.mp.dps)
    worst = {}
    cases = [(1, 1, 3, "0.20"), (2, 1, 2, "0.13"),
             (3, 1, 3, "0.25"), (3, 2, 3, "0.25"),
             (3, 1, 4, "0.17"), (4, 2, 5, "0.08"),
             (4, 3, 5, "0.08"), (4, 1, 2, "0.125")]
    for n, p, q, eta in cases:
        value, errors = run_case(n, p, q, mp.mpf(eta))
        print(f"n={n} gamma/pi={p}/{q} eta={eta} Z={mp.nstr(value, 15)}")
        for key, error in errors.items():
            worst[key] = max(worst.get(key, 0), error)
    print("Maximum relative errors")
    for key, error in worst.items():
        print(f"  {key}: {mp.nstr(error, 6)}")
    if max(worst.values()) >= mp.mpf("1e-70"):
        raise ArithmeticError("A relative error reached 1e-70")
    print("PASS. All finite-size relative errors are below 1e-70.")


if __name__ == "__main__":
    main()
