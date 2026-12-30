"""Finite geometry checks for window.md, lowT.md and density.md. Standard library."""
from itertools import product


def require(ok, *info):
    if not ok:
        raise ArithmeticError(info)


def box(a, b):
    return set(product(range(a, b+1), repeat=2))


def neighbours(p):
    x, y = p
    return {(x+i, y+j) for i, j in product((-1, 0, 1), repeat=2) if i or j}


def parts(s):
    left = set(s)
    while left:
        q = left.pop()
        comp = {q}
        fringe = [q]
        while fringe:
            q = fringe.pop()
            nxt = adj[q] & left
            left.difference_update(nxt)
            comp.update(nxt)
            fringe.extend(nxt)
        yield comp


outer = box(-1, 4)
adj = {q: neighbours(q) & outer for q in outer}


def collars():
    inner = sorted(box(0, 3))
    count = holes = diagonal = 0
    for mask in range(1, 1 << 16):
        s = {x for i, x in enumerate(inner) if mask & (1 << i)}
        if next(parts(s)) != s:
            continue
        count += 1
        collar = set().union(*(adj[q] for q in s)) - s
        for region in parts(outer - s):
            rim = region & collar
            require(rim and next(parts(rim)) == rim, mask, rim)
            holes += (-1, -1) not in region
            # Four-connectivity can fail at a diagonal contact.
            reach = {next(iter(rim))}
            while True:
                old = len(reach)
                for a, b in tuple(reach):
                    reach.update({(a-1, b),(a+1, b),(a, b-1),(a, b+1)} & rim)
                if old == len(reach):
                    break
            diagonal += reach != rim
    require(holes and diagonal)
    print("4x4 connected sets, holes, non-axially-connected collars", count, holes, diagonal)


def profile_tests():
    count = sharp = missing_factor = 0
    for middle in product((-1, 1), repeat=9):
        def spin(k):
            return -1 if k < 0 else 1 if k >= len(middle) else middle[k]
        switches = sum(spin(i) != spin(i-1) for i in range(10))
        for step in range(-5, 6):
            cost = sum(spin(j) != spin(j-step) for j in range(-6, 16))
            require(cost <= switches * abs(step), middle, step)
            count += 1
            sharp += cost == switches * abs(step) and step != 0
            missing_factor += cost > abs(step)
    require(sharp and missing_factor)
    print("shift checks, nonzero equality, failures without switch count", count, sharp, missing_factor)


def cuts():
    # All spins in a cube of side 2. Two unrelated choices of exterior signs.
    # A residual edge must be broken in the original field. On other edges
    # we allow arbitrary bubble changes, which tests a larger class of pairs.
    v = list(product((0, 1), repeat=3))
    edges = [(i, j) for j, y in enumerate(v) for i, x in enumerate(v[:j])
             if sum(a != b for a, b in zip(x, y)) == 1]
    bits = list(product((-1, 1), repeat=8))
    split = {s: {e for e in edges if s[e[0]] != s[e[1]]} for s in bits}
    tested = strict = 0
    for residual in bits:
        wrong = [i for i, z in enumerate(residual) if z < 0]
        mass = len(split[residual])
        if 0 < len(wrong) <= 4:
            require(8*mass**3 >= len(wrong)**2)
        for raw in bits:
            if not split[residual] <= split[raw]:
                continue
            after = tuple(z*r for z, r in zip(raw, residual))
            require(len(split[raw]) - len(split[after]) == mass)
            for boundary in [bits[0], tuple((-1)**sum(x) for x in v)]:
                def penalty(s):
                    return len(split[s]) + 3*sum(x != y for x, y in zip(s, boundary))
                gain = penalty(raw)-penalty(after)
                require(gain >= mass-3*len(wrong))
                strict += gain > mass-3*len(wrong)
                tested += 1
    require(strict)
    print("cube cuts, strict inequalities", tested, strict)


if __name__ == "__main__":
    collars()
    profile_tests()
    cuts()
    print("PASS")
