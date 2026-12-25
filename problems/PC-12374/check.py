"""Exact Pauli commutator certificate for PC-12374."""
from itertools import product
from fractions import Fraction as Q
from collections import defaultdict, Counter


def canonical(word):
    w = word.strip("I")
    return min(w, w[::-1])


def words(k):
    for size in range(1, k + 1):
        for v in product("IXYZ", repeat=size):
            w = "".join(v)
            if canonical(w) == w:
                yield w


def deriv(w):
    # d <w>/dt = <i[H,w]>. Start with the two adjacent outside sites.
    n = len(w)
    out = defaultdict(Q)
    terms = [(j, "ZZ", Q(-1)) for j in range(n+1)]
    for j in range(1, n+1):
        terms.extend([(j, "X", Q(21, 20)), (j, "Z", Q(-1, 2))])
    for j, op, coeff in terms:
        v = list("I" + w + "I")
        phase = 0
        for k, c in enumerate(op, start=j):
            old = v[k]
            if old == "I":
                v[k] = c
            elif old == c:
                v[k] = "I"
            else:
                phase += 1 if c+old in ("XY", "YZ", "ZX") else -1
                v[k] = next(a for a in "XYZ" if a not in (c, old))
        if phase % 2:
            out[canonical("".join(v))] += -2 * phase * coeff
    return {k: c for k, c in out.items() if c}


def add_scaled(row, a, other):
    for w, v in other.items():
        row[w] = row.get(w, Q(0)) + a*v
        if not row[w]:
            del row[w]


def basis(limit, order):
    # Second component records row operations on the generator words.
    rows = {}
    for word in ["E", *words(limit)]:
        row = {"ZZ": Q(-1), "X": Q(21, 20), "Z": Q(-1, 2)} if word == "E" else deriv(word)
        trace = {word: Q(1)}
        while row:
            key = max(row, key=order)
            if key not in rows:
                den = row[key]
                rows[key] = ({w: v/den for w, v in row.items()},
                             {w: v/den for w, v in trace.items()})
                break
            value = -row[key]
            add_scaled(row, value, rows[key][0])
            add_scaled(trace, value, rows[key][1])
    low = {k: pair for k, pair in rows.items() if len(k) <= 3}
    for k in sorted(low, key=order):
        for key, (row, trace) in low.items():
            if k != key and k in row:
                value = -row[k]
                add_scaled(row, value, low[k][0])
                add_scaled(trace, value, low[k][1])
    return low


def apply(w, mask):
    # Independent computational-basis action on sites ordered low bit first.
    phase = 1
    for i, c in enumerate(w):
        if c in "YZ" and mask & (1 << i):
            phase *= -1
        if c in "XY":
            mask ^= (1 << i)
        if c == "Y":
            phase *= 1j
    return phase, mask


def matrix_check(w):
    # On a six-site open segment compare i[20H,w] to an independently
    # projected Pauli expansion. The support of w stays off the endpoints.
    n = 6
    original = "I" + w
    terms = [(21, "I"*i + "X") for i in range(n)]
    terms += [(-10, "I"*i + "Z") for i in range(n)]
    terms += [(-20, "I"*i + "ZZ") for i in range(n-1)]
    out = defaultdict(int)
    for coeff, term in terms:
        pauli = ""
        for a, b in zip(term.ljust(n, "I"), original.ljust(n, "I")):
            pauli += "IXYZ"["IXYZ".index(a) ^ "IXYZ".index(b)]
        values = set()
        for mask in range(1 << n):
            u, i = apply(original, mask)
            v, j = apply(term, i)
            r, k = apply(term, mask)
            s, l = apply(original, k)
            t, m = apply(pauli, mask)
            assert j == l == m
            values.add(1j * coeff * (u*v-r*s) / t)
        assert len(values) == 1
        value = values.pop()
        assert value.imag == 0
        out[canonical(pauli)] += int(value.real)
    assert {k: Q(c, 20) for k, c in out.items() if c} == deriv(w)


def order(w):
    return len(w), w


if __name__ == "__main__":
    for w in words(4):
        matrix_check(w)
    print("Six-site matrix checks", len(list(words(4))))
    ranks = [len(basis(k, order)) for k in (2, 3, 4, 5)]
    print("Low-range ranks with energy at cutoffs 2 through 5", ranks)
    assert ranks == [9, 14, 15, 15]
    rows = basis(4, order)
    mult = Counter(canonical("".join(w)) for w in product("IXYZ", repeat=3))
    del mult[""]
    free = [w for w in words(3) if w not in rows]
    assert sum(mult.values()) == 63 and len(mult) == 33
    assert len(free) == 18
    print("Free", " ".join(free))
    sq_f, sq_t = Q(sum(mult[k] for k in free)), Q(0)
    for k in sorted(rows, key=order):
        row, trace = rows[k]
        # Replay the certificate, including cancellation of all long words.
        replay = {}
        for w, a in trace.items():
            if w == "E":
                add_scaled(replay, a, {"ZZ": Q(-1), "X": Q(21, 20), "Z": Q(-1, 2)})
            else:
                add_scaled(replay, a, deriv(w))
        assert replay == row and row[k] == 1 and set(row) <= set(free) | {k}
        rhs = " ".join(f"{-v}*{w}" for w, v in sorted(row.items()) if w != k)
        cert = " ".join(f"{a}*{w}" for w, a in sorted(trace.items()))
        print(k, "from free:", rhs or "0", "| certificate:", cert)
        sq_f += mult[k]*sum(abs(v) for w, v in row.items() if w != k)**2
        sq_t += mult[k]*(4*sum(abs(a) for w, a in trace.items() if w != "E"))**2
    print("Squared coefficients", sq_f, sq_t)
    assert sq_f == Q(320051367, 3136000) < 11**2
    assert sq_t == Q(838426025447363, 2382392250000) < 19**2
