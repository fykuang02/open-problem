"""Price the signed residual of Huang's fixed c2_orth certificate by loop geometry."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

from spectrum import price
from local import ORIGINAL_WORDS, strengthen

HERE = Path(__file__).resolve().parent
SCALE = 2**85  # 2 * 2**36 * (2**24)**2
ORIGINAL = Q(25523538596606410001996197, 38685626227668133590597632)
TARGET = Q("0.658674")
ZERO = (0,) * 4


def move(point, axis, step):
    return point[:axis] + (point[axis] + step,) + point[axis + 1 :]


def walk(word, start):
    pt = start
    for ch in word:
        d = int(ch)
        assert 0 <= d < 8
        axis = d % 4
        new = move(pt, axis, 1 if d < 4 else -1)
        yield (min(pt, new), axis)
        pt = new
    assert pt == start


@lru_cache(None)
def faces(link):
    pt, axis = link
    return tuple(
        (min(axis, d), max(axis, d), x)
        for d in range(4)
        if d != axis
        for x in (pt, move(pt, d, -1))
    )


@lru_cache(None)
def energy_bucket(rows):
    # r = 50 R. Then 1000 * 2/sum(1/R) = 40/sum(1/r).
    return -((-40) // sum(Q(1, r) for r in rows))


def group(key):
    paths, *offsets = key.split("@")
    starts = [ZERO] + [tuple(map(int, ds.split(","))) for ds in offsets]
    words = paths.split("|")
    assert len(starts) == len(words) and all(len(s) == 4 for s in starts)
    loops = [list(walk(w, s)) for w, s in zip(words, starts)]
    counts = Counter(e for path in loops for e in path)
    # With span <=5 no two vertices can be spuriously adjacent mod L>=7.
    # For longer supports just use the universal bounds.
    vertices = [v for pt, d in counts for v in (pt, move(pt, d, 1))]
    if any(max(x) - min(x) > 5 for x in zip(*vertices)):
        return -1
    rows = {e: 198 for e, n in counts.items() if n == 1}
    if not rows:
        return -1
    adjacent = set()
    for path in loops:
        # Put the cut in a gap if possible. No adjacency across the cut.
        for i, x in enumerate(path):
            if x not in rows or x[1] == path[i - 1][1]:
                path = path[i:] + path[:i]
                break
        adjacent.update(
            (x, y) for x, y in zip(path, path[1:]) if x in rows and y in rows
        )
    seen = defaultdict(list)
    for e in rows:
        for face in faces(e):
            for other in seen[face]:
                c = 33 if (other, e) in adjacent or (e, other) in adjacent else 50
                rows[e] += c
                rows[other] += c
            seen[face].append(e)
    return energy_bucket(tuple(sorted(rows.values())))


def aggregate(keys, residual):
    assert {
        k: v for k, v in zip(keys, residual, strict=True) if k in ORIGINAL_WORDS
    } == ORIGINAL_WORDS
    # Keep separate negative masses for one and multiple traces for the old bound.
    mass = defaultdict(lambda: [0, 0, 0, 0])
    for key, v in zip(keys[1:], residual[1:], strict=True):
        if v:
            row = mass[group(key)]
            row[0] += 1
            row[1 if v > 0 else 2 + int("|" in key)] += abs(v)
    lines = [
        "# constant numerator (common denominator 2^85)",
        str(residual[0]),
        "# E*1000 rounded up (-1 = no cut), count, positive, negative single, negative multiple",
    ]
    lines.extend(" ".join(map(str, (k, *mass[k]))) for k in sorted(mass))
    return "\n".join(lines) + "\n"


def verify(data):
    lines = [line for line in data.splitlines() if line and not line.startswith("#")]
    base = Q(int(lines[0]), SCALE)
    old = triangle = total = 0
    count = priced = 0
    for line in lines[1:]:
        bucket, n, pos, neg, multi = map(int, line.split())
        assert min(n, pos, neg, multi) >= 0 and bucket >= -1
        energy = None if bucket == -1 else Q(bucket, 1000)
        count += n
        priced += n * (bucket >= 0)
        old += 2 * pos + neg + 2 * multi
        triangle += 2 * pos + neg + multi
        total += pos * price(energy, 1) + (neg + multi) * price(energy, -1)
    old = base + Q(old, 2 * SCALE)
    simple = base + Q(triangle, 2 * SCALE)
    new = base + Q(total, 10**6 * SCALE)
    print("Residual count, with energy, bins:", count, priced, len(lines) - 1)
    print("Constant:", base, float(base))
    print("Original:", old, float(old))
    print("Triangle only:", simple, float(simple))
    print("Signed spectral bound:", new, float(new))
    assert old == ORIGINAL and old < Q(33, 50)
    assert new < simple < old
    final = strengthen(new, group, SCALE)
    assert final < TARGET
    return final


if __name__ == "__main__":
    from spectrum import check

    check()
    verify((HERE / "residual.txt").read_text("ascii"))
