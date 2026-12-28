"""Check local Pauli transitions underlying the infinite-chain proof."""
from collections import Counter
from itertools import product

# (phase, letter) in the product of two one-site Paulis.
def mul(s, t):
    if s == "I" or t == "I":
        return 1, t if s == "I" else s
    if s == t:
        return 1, "I"
    u = next(x for x in "XYZ" if x not in (s, t))
    return (1j if s+t in ("XY", "YZ", "ZX") else -1j), u


def act(h, w):
    """Return [h,w]/(2i) for one Hamiltonian term and one word."""
    result = w.copy()
    phase = 1
    for i, x in h.items():
        z, t = mul(x, result.get(i, "I"))
        phase *= z
        if t == "I":
            result.pop(i)
        else:
            result[i] = t
    return int(phase.imag), result


def moves(w):
    for i in w:
        for op, name in (("X", "g"), ("Z", "h")):
            sign, v = act({i: op}, w)
            if sign:
                yield name, sign, v
    for i in sorted(set(w) | {i-1 for i in w}):
        sign, v = act({i: "Z", i+1: "Z"}, w)
        if sign:
            yield "bond", sign, v


def bits(w):
    return (int(w[min(w)] == "Z"), int(w[max(w)] == "Z"))


def p(w):
    return 2*max(w)-bits(w)[1]


def left(w):
    return 2*min(w)+bits(w)[0]


def degree(w):
    return max(1, p(w)-left(w)+2)


def transverse(w, cut):
    return sum(i >= cut and x in "XY" for i, x in w.items())


counts = Counter()
for size in range(1, 6):
    for raw in product("IXYZ", repeat=size):
        if "I" in (raw[0], raw[-1]):
            continue
        w = {i: x for i, x in enumerate(raw) if x != "I"}
        counts["words"] += 1
        rises = []
        for name, sign, v in moves(w):
            counts["moves"] += 1
            assert abs(p(v)-p(w)) <= 1
            assert abs(degree(v)-degree(w)) <= 1
            if p(v) == p(w)+1:
                rises.append((name, sign, v))
            if degree(v) == degree(w)+1:
                assert p(v) == p(w)+1 or left(v) == left(w)-1
            for cut in range(-1, size+2):
                t = transverse(v, cut)-transverse(w, cut)
                assert abs(t) <= 1
                if t > 0:
                    assert name == "g" and set(v) == set(w)
                    changed = [j for j in w if w[j] != v[j]]
                    assert len(changed) == 1 and changed[0] >= cut
                    assert (w[changed[0]], v[changed[0]], sign) == ("Z", "Y", -1)
        assert len(rises) == 1
        name, sign, v = rises[0]
        a, b = bits(w)
        assert int(name == "g") == b
        assert sign == (1 if w[max(w)] == "X" else -1)
        assert degree(v) == degree(w)+1
        competing = []
        for kind, coeff, u in moves(v):
            if u == w:
                assert coeff == -sign and kind == name
                continue
            assert p(u) >= p(w)+1
            assert degree(u) >= degree(w)
            if degree(u) == degree(w):
                competing.append((kind, u))
        assert len(competing) <= 1
        if competing:
            counts["matches"] += 1
            kind, u = competing[0]
            assert degree(w) >= 2
            assert p(u) == p(w)+1 and left(u) == left(w)+1
            assert bits(u) == (1-a, 1-b)
            assert int(kind == "g") == 1-a
            assert len(u)-len(w) == 1-a-b
            # Equality of powers in the squared coefficient rescaling.
            assert sum(bits(u))+2*b-2*(1-a) == sum(bits(w))
print(f"Checked {counts['words']} words with span <= 5 and {counts['moves']} Pauli moves.")
print(f"Unique raised outputs and {counts['matches']} matching competitors passed.")
print("Only the transverse field raises the flip count at each tested cut.")


def change(s, old, new):
    for j, letter in enumerate(s):
        if letter == old:
            yield s[:j]+(new,)+s[j+1:]


tested = 0
for m in range(1, 8):
    for s in product("XYZ", repeat=m):
        result = Counter()
        for r in change(s, "Z", "Y"):
            result.update(change(r, "Y", "Z"))
        for r in change(s, "Y", "Z"):
            result.subtract(change(r, "Z", "Y"))
        assert result == Counter({s: s.count("Z")-s.count("Y")})
        assert result[s] >= m-2*(s.count("X")+s.count("Y"))
        tested += 1
print(f"Verified the raising-operator commutator on {tested} words at fixed occupied sites.")
print("Finite identities only. No numerical inference of relaxation.")
