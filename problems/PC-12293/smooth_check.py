"""Exact checks of the four tab choices in smooth.md. Run with Python 3."""

from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from itertools import product
from math import prod


# Each pair (p,q) weights products +1 and -1 respectively, so K=log(p/q)/2.
# The extra factor sqrt(p*q) per interaction cancels in the mixed ratio.
ONE = (1, 1)
MODELS = {
    "independent": (ONE, ONE, ONE, ONE),
    "nearest": ((3, 1), (3, 1), ONE, ONE),
    "both diagonals": ((3, 1), (3, 1), (9, 8), ONE),
    "anisotropic + plaquettes": ((4, 1), (3, 1), (9, 8), (11, 10)),
}


def partition(heights, model):
    """Column transfer. Bottom two sites are always present, top site optional."""
    horizontal, vertical, diagonal, plaquette = model
    previous = {(): 1}
    for height in heights:
        current = {}
        for right in product((-1, 1), repeat=height):
            inside = prod(vertical[a != b] for a, b in zip(right, right[1:]))
            total = 0
            for left, weight in previous.items():
                factor = prod(horizontal[a != b] for a, b in zip(left, right))
                factor *= prod(diagonal[a != b] for a, b in zip(left[1:], right))
                factor *= prod(diagonal[a != b] for a, b in zip(left, right[1:]))
                for y in range(1, min(len(left), len(right))):
                    factor *= plaquette[left[y-1]*left[y] != right[y-1]*right[y]]
                total += weight * factor
            current[right] = inside * total
        previous = current
    return sum(previous.values())


def counts(heights, radius):
    """Each nonempty translated window has one integer mask of occupied sites."""
    masks = defaultdict(int)
    side = 2*radius + 1
    for x, height in enumerate(heights):
        for y in range(height):
            for dx, dy in product(range(side), repeat=2):
                masks[x-dx, y-dy] |= 1 << (side*dx + dy)
    return Counter(masks.values())


def check(k, pairs):
    distance = 6*k + 10
    starts = [3 + i*(2*distance + 5) for i in range(pairs)]
    width = starts[-1] + distance + 5
    domains = []
    for i, j in product((0, 1), repeat=2):  # 00, 01, 10, 11
        heights = [2]*width
        for x in starts:
            heights[x:x+2] = [2+i]*2
            heights[x+distance:x+distance+2] = [2+j]*2
        domains.append(heights)
    print(f"k={k}, separation={distance}, pairs={pairs}, width={width}")
    for r in [*range(k+1), distance//2]:
        a, b, c, d = [counts(h, r) for h in domains]
        difference = sum(abs(a[p]+d[p]-b[p]-c[p]) for p in set(a)|set(b)|set(c)|set(d))
        assert (difference == 0) == (r <= k)
        print(f"  radius {r:2}: sum of absolute mixed pattern counts = {difference}")
    for name, model in MODELS.items():
        a, b, c, d = [partition(h, model) for h in domains]
        gap = a*d - b*c
        assert gap == 0 if name == "independent" else gap > 0
        with localcontext() as context:
            context.prec = 12
            excess = Decimal(gap)/Decimal(b*c) if gap else Decimal(0)
        print(f"  {name:26} exact gap sign = {(gap > 0) - (gap < 0):+d}, ratio - 1 = {excess}")


if __name__ == "__main__":
    check(2, 2)
    check(3, 1)
