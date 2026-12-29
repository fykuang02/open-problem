"""Exact finite-algebra cross-check of the four source legs in SHELLS.md.

Run with "python -IBSO audit_legs.py". Only the Python standard library is used.

This is a diagnostic of the algebra, not a four-mode approximation to the
Hubbard Gibbs state. It tests the sign, amputation and treatment of quadratic
residuals by two calculations in a toy model with four modes (up, down,
down, up), a density interaction and pair transfer. The direct calculation
has four independent Grassmann sources, even when the two tested pairs
coincide. The other calculation has no sources and proceeds shell by shell.
The two calculations share the elementary exterior-algebra operations.

All coefficients are rational. The mode measure and volume are normalized
to one. No numerical threshold for a multiscale estimate is inferred.
"""

from fractions import Fraction as Q
from itertools import combinations
from math import factorial, prod


# A bit mask indexes a monomial with generators in increasing order.
# Slots 2*i, 2*i+1 are bar(psi_i), psi_i. Slots 8..11 are eta_1..eta_4.
MODES = range(4)
N_GENERATORS = 12
FIELD_MASK = (1 << 8) - 1
SOURCE_MASK = ((1 << N_GENERATORS) - 1) ^ FIELD_MASK
DENSITIES = tuple(3 << (2*i) for i in MODES)
INVERSE_FREE = tuple(map(Q, (5, 7, 11, 13)))
ONE = {0: Q(1)}


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def add(a, b, scale=Q(1)):
    """Return a + scale * b, omitting zero monomials."""
    result = a.copy()
    for mask, coeff in b.items():
        result[mask] = result.get(mask, Q(0)) + scale * coeff
    return {mask: v for mask, v in result.items() if v}


def multiply(a, b):
    result = {}
    for left, x in a.items():
        for right, y in b.items():
            if left & right:
                continue
            swaps = sum((right & ((1 << i) - 1)).bit_count()
                        for i in range(N_GENERATORS) if left & (1 << i))
            mask = left | right
            result[mask] = result.get(mask, Q(0)) + (-1)**swaps * x * y
    return {mask: v for mask, v in result.items() if v}


def monomial(slots, coeff=Q(1)):
    result = {0: coeff}
    for i in slots:
        result = multiply(result, {1 << i: Q(1)})
    return result


def exp_even(a):
    require(all(mask and mask.bit_count() % 2 == 0 for mask in a),
            "exp requires a nilpotent even element")
    total = power = ONE
    for n in range(1, N_GENERATORS // 2 + 1):
        power = multiply(power, a)
        total = add(total, power, Q(1, factorial(n)))
    return total


def log_nonconstant(a):
    """Return log(a/a[0]). Positive degree starts at two."""
    require(a.get(0) and all(mask.bit_count() % 2 == 0 for mask in a),
            "log requires an even element with nonzero scalar part")
    h = {mask: v / a[0] for mask, v in a.items() if mask}
    total = {}
    power = ONE
    for n in range(1, N_GENERATORS // 2 + 1):
        power = multiply(power, h)
        total = add(total, power, Q((-1)**(n-1), n))
    return total


def gaussian(a, covariance, retain_fields):
    """E_g a(X+Y) with diagonal g, setting X to zero for a full trace.

    Each adjacent bar(psi_i) psi_i can be left in X or contracted
    with value -g_i. There are no crossings between such pairs.
    """
    for m, g in zip(DENSITIES, covariance):
        contracted = {k ^ m: -g*v for k, v in a.items() if k & m == m}
        a = add(a, contracted)
    if retain_fields:
        return a
    return {k: v for k, v in a.items() if not k & FIELD_MASK}


def interaction():
    action = {}
    for i, j in combinations(MODES, 2):
        action = add(action, monomial((2*i, 2*i+1, 2*j, 2*j+1),
                                       Q(i+j+1, 13)))
    # Ordered bar(up) bar(down) down up and the reverse pair transfer.
    action = add(action, monomial((0, 2, 5, 7), Q(2, 17)))
    action = add(action, monomial((6, 4, 3, 1), Q(2, 17)))
    for i in MODES:
        action = add(action, monomial((2*i, 2*i+1), Q(i+1, 19)))
    return action


def direct_log(action, labels):
    """Log of the direct source generating function, scalar removed."""
    a, b, c, d = labels
    exponent = add({}, action, -1)
    for pair in ((8, 2*a+1), (9, 2*b+1), (2*c, 10), (2*d, 11)):
        exponent = add(exponent, monomial(pair))
    covariance = [1/x for x in INVERSE_FREE]
    return log_nonconstant(gaussian(exp_even(exponent), covariance, False))


def terminal(action, fraction, schedule):
    """Run the enlarged-slot recursion, retaining all four formal modes.

    At entry, r_i is the remaining free fraction for mode i. Absorb
    fraction * n_i by D_i <- D_i + r_i * fraction * n_i. Insert the
    remaining quadratic term exactly once. At r_i=0 a diagonal quadratic
    is pure source and cannot enter the connected quartic coefficient.
    """
    inverse = list(INVERSE_FREE)
    remaining = [Q(1)] * 4
    for portions in schedule:
        require(len(portions) == 4, "schedule width")
        for i, m in enumerate(DENSITIES):
            require(0 <= portions[i] <= remaining[i], "invalid split")
            n = action.get(m, Q(0))
            inverse[i] += fraction * remaining[i] * n
            require(inverse[i] != 0, "singular step")
            remove = fraction if remaining[i] else Q(1)
            action = add(action, {m: n}, -remove)
        covariance = [x/y for x, y in zip(portions, inverse)]
        averaged = gaussian(exp_even(add({}, action, -1)), covariance, True)
        action = add({}, log_nonconstant(averaged), -1)
        require(all(k.bit_count() != 2 or k in DENSITIES for k in action),
                "non-diagonal quadratic action")
        remaining = [r-x for r, x in zip(remaining, portions)]
    require(not any(remaining), "unfinished shell schedule")
    # Once a mode freezes its inverse no longer changes.
    return action, inverse


def main():
    h = Q(1, 2)
    schedules = (
        ((1, 1, 1, 1),),
        ((h, h, 0, 0), (h, h, 1, 1)),
        ((1, 1, h, h), (0, 0, h, h)),
        ((h, h, 0, 0), (h, h, h, h), (0, 0, h, h)),
        ((1, 0, h, 0), (0, h, h, h), (0, h, 0, h)),
    )
    # Entries are outgoing up/down and incoming down/up in source order.
    tests = ((0, 1, 2, 3), (0, 1, 1, 0), (3, 2, 2, 3))
    action = interaction()
    logs = {labels: direct_log(action, labels) for labels in tests}
    # The coincident tests give all four exact interacting propagators.
    full = {}
    for labels in tests[1:]:
        for i, j in ((0, 3), (1, 2)):
            require(labels[i] == labels[j], "diagonal source labels")
            mask = (1 << (8+i)) | (1 << (8+j))
            full[labels[i]] = logs[labels][mask]
    require(len(full) == 4 and all(full.values()), "missing two-point function")

    count = 0
    for fraction in (Q(0), Q(1, 3), Q(1)):
        for schedule in schedules:
            end, inv = terminal(action, fraction, schedule)
            for labels in tests:
                a, b, c, d = labels
                ordered = monomial((2*a, 2*b, 2*c+1, 2*d+1))
                ((mask, sign),) = ordered.items()
                quartic = sign * end.get(mask, Q(0))
                connected = logs[labels].get(SOURCE_MASK, Q(0))
                require(connected != 0, "vacuous four-point test")
                desc = str((fraction, schedule, labels))
                require(connected == -quartic / prod(inv[i] for i in labels),
                        "source coefficient mismatch " + desc)
                direct = -connected / prod(full[i] for i in labels)
                ratio = quartic / prod(inv[i]*full[i] for i in labels)
                require(direct == ratio, "amputation mismatch " + desc)
                count += 1
    require(count == 45, "case count")
    print("PASS 45 exact Grassmann checks: 5 shell schedules x 3 pair choices x 3 absorption fractions")


if __name__ == "__main__":
    main()
