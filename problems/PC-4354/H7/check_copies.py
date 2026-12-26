"""Finite check of the three-copy compression in NONRESONANT.md, Section 4.

Each copy has four excitation modes. Test all physical columns embedded with
both auxiliary copies in their vacuum. The CAR action uses all 12 modes of
the joint Fock space. The two field weights are small test cases. The general
compression identity and the shell bounds require the analytic proof.
Python 3.10 or newer, standard library only.
"""
from collections import defaultdict
from itertools import product


# A scalar is an integer combination of sqrt(RAD[i]) for i = 0,1,2,3.
# sqrt(RAD[i])*sqrt(RAD[j]) = RAD[i & j] * sqrt(RAD[i ^ j]).
# A sparse vector maps (Fock bit string, radical index) to an integer.
RAD = (1, 2, 3, 6)
MODES = 4
DIM = 1 << MODES

# Each entry (u,k) denotes u*sqrt(RAD[k]). Row 0 selects the physical
# copy without rotation. Rows 1,2,3 divided by sqrt(12) give a real
# orthogonal matrix, with common physical coefficient 2/sqrt(12)=1/sqrt(3).
ROWS = (
    ((1, 0), (0, 0), (0, 0)),
    ((2, 0), (2, 1), (0, 3)),
    ((2, 0), (-1, 1), (1, 3)),
    ((2, 0), (-1, 1), (-1, 3)),
)


def check_rotation():
    for i, j in product(range(1, 4), repeat=2):
        dot = [0]*4
        for (u, k), (v, ell) in zip(ROWS[i], ROWS[j], strict=True):
            dot[k ^ ell] += u*v*RAD[k & ell]
        if dot != [12*int(i == j), 0, 0, 0] or ROWS[i][0] != (2, 0):
            raise ArithmeticError(("rotation", i, j, dot))


def add(*terms):
    out = defaultdict(int)
    for scale, vec in terms:
        for key, value in vec.items():
            out[key] += scale*value
    return {key: value for key, value in out.items() if value}


def field(vec, row, mode, create):
    """Apply one excitation operator with the specified unnormalized row."""
    out = defaultdict(int)
    for copy, (u, k) in enumerate(ROWS[row]):
        if u == 0:
            continue
        bit = 1 << (MODES*copy + mode)
        for (s, ell), value in vec.items():
            if bool(s & bit) == create:
                continue
            # Count occupied lower modes across all copies for the CAR sign.
            sign = (-1)**((s & (bit-1)).bit_count())
            out[s ^ bit, k ^ ell] += sign*value*u*RAD[k & ell]
    return {key: value for key, value in out.items() if value}


def electron(vec, row, spin, create, weight):
    # One empty-side mode and one filled-side mode per spin. The electron
    # annihilator is u/sqrt(1+w^2), u = a_empty + w a_filled^dagger,
    # with free-sea density w^2/(1+w^2). Leave the denominator out on
    # both sides, along with sqrt(12) for each rotated linear field.
    return add((1, field(vec, row, 2*spin, create)),
               (weight, field(vec, row, 2*spin+1, not create)))


def centered_cubic(vec, row, spin, create, weight):
    # (u_other^dagger u_other - w^2) u_spin^(#) is purely degree three
    # in normal order. In a rotated row the density has an additional
    # factor of 12, so its vacuum contraction must be scaled as well.
    v = electron(vec, row, spin, create, weight)
    tmp = electron(v, row, 1-spin, False, weight)
    density = electron(tmp, row, 1-spin, True, weight)
    contraction = (12 if row else 1)*weight**2
    return add((1, density), (-contraction, v))


def column(rotated, weight, spin, create, pattern, m, n, s):
    # The three normal orders are W A B, A^dagger W B, A^dagger B^dagger W.
    # The two linear fields may overlap after erasure of the copy labels.
    a, b, w = (1, 2, 3) if rotated else (0, 0, 0)
    v = {(s, 0): 1}
    if pattern == 0:
        v = field(field(v, b, n, False), a, m, False)
        return centered_cubic(v, w, spin, create, weight)
    if pattern == 1:
        v = field(v, b, n, False)
        v = centered_cubic(v, w, spin, create, weight)
        return field(v, a, m, True)
    v = centered_cubic(v, w, spin, create, weight)
    return field(field(v, b, n, True), a, m, True)


def verify():
    check_rotation()
    count = 0
    for case in product((1, 2), (0, 1), (False, True), range(3),
                        range(MODES), range(MODES), range(DIM)):
        lifted = column(True, *case)
        # Compression keeps precisely the states with no auxiliary excitations.
        projected = {key: value for key, value in lifted.items() if key[0] < DIM}
        physical = column(False, *case)
        # Clearing all five rotation denominators changes 3^(-5/2)
        # into (sqrt(12)/sqrt(3))^5 = 2^5 = 32.
        if add((1, projected), (-32, physical)):
            raise ArithmeticError(("compression", case))
        count += 1
    if count != 6144:
        raise ArithmeticError(("coverage", count))
    print("PASS degree-five CAR compression, Fock dimension", DIM**3,
          "projected columns", count)


if __name__ == "__main__":
    verify()
