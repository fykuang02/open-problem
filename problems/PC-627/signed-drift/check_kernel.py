"""Exact spin and two-current checks of a reversible displacement kernel.

Each undirected cycle edge has exp(K) = a/b.  The two calculations share
only the cycle and the coupling.  The current enumeration sums arbitrary
copy counts by parity and support before testing connectivity.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def spin_kernel(n, a, b):
    """Enumerate the spin law, including all coincidences in the four-point sum."""
    partition = 0
    pairs = [0] * n
    mixed = [[0] * n for _ in range(n)]
    for spins in product((-1, 1), repeat=n):
        equal = sum(spins[i] == spins[i - 1] for i in range(n))
        weight = a ** (2 * equal) * b ** (2 * (n - equal))
        sums = [
            sum(spins[z] * spins[(z + y) % n] for z in range(n))
            for y in range(n)
        ]
        partition += weight
        for x in range(n):
            weighted_pair = weight * spins[0] * spins[x]
            pairs[x] += weighted_pair
            for y in range(n):
                mixed[x][y] += weighted_pair * sums[y]
    g = [Fraction(value, partition) for value in pairs]
    kernel = [
        [Fraction(mixed[x][y], partition) - n * g[x] * g[y] for y in range(n)]
        for x in range(n)
    ]
    return g, kernel


def current_tables(n, a, b):
    """Group a single current by its root, sink and mask of occupied edges."""
    # The three weights 1, sinh(K), cosh(K)-1 are scaled by 2ab per edge.
    weights = (2 * a * b, a * a - b * b, (a - b) ** 2)
    tables = [defaultdict(int) for _ in range(n)]
    for states in product(range(3), repeat=n):
        support = sum(1 << j for j, state in enumerate(states) if state)
        boundary = [
            j for j in range(n) if (states[j - 1] == 1) != (states[j] == 1)
        ]
        weight = prod(weights[state] for state in states)
        if not boundary:
            # The two sources of a current can coincide and then cancel.
            for root in range(n):
                tables[root][root, support] += weight
        elif len(boundary) == 2:
            u, v = boundary
            tables[u][v, support] += weight
            tables[v][u, support] += weight
    return tables


def disconnected_row(n, x, first, second):
    """Return disconnection mass and joint masses with the sign-symmetrized sink gap."""
    left = (1 << x) - 1
    right = ((1 << n) - 1) ^ left
    disconnected = 0
    counts = [0] * n
    for (u, mask_u), weight_u in first.items():
        for (v, mask_v), weight_v in second.items():
            support = mask_u | mask_v
            # On a cycle either of the two full arcs connects the roots.
            if support & left == left or support & right == right:
                continue
            weight = weight_u * weight_v
            disconnected += weight
            counts[(v - u) % n] += weight
            counts[(u - v) % n] += weight
    total = sum(first.values()) * sum(second.values())
    return Fraction(disconnected, total), [Fraction(c, 2 * total) for c in counts]


def principal_minor(matrix, indices):
    value = 0
    for order in permutations(indices):
        inversions = sum(u > v for u, v in combinations(order, 2))
        value += (-1) ** inversions * prod(
            matrix[u][v] for u, v in zip(indices, order)
        )
    return value


def verify(n, a, b):
    g, kernel = spin_kernel(n, a, b)
    susceptibility = sum(g)
    tables = current_tables(n, a, b)
    # Sampling currents proportional to their weights over all possible
    # sinks gives the intended sink law, checked independently on each root.
    for root, table in enumerate(tables):
        total = sum(table.values())
        for sink in range(n):
            mass = sum(w for (v, _), w in table.items() if v == sink)
            require(Fraction(mass, total) == g[(sink - root) % n] / susceptibility,
                    f"sink law at {root}, {sink}")

    disconnection = []
    transitions = []
    for x in range(n):
        prob, joint = disconnected_row(n, x, tables[0], tables[x])
        require(sum(joint) == prob and joint[0] == 0, f"sink mass at {x}")
        disconnection.append(prob)
        if x:
            require(prob > 0, f"empty conditioning event at {x}")
            row = [mass / prob for mass in joint]
            require(sum(row[1:]) == 1 and min(row) >= 0, f"Markov row {x}")
        else:
            require(prob == 0, "coincident roots cannot disconnect")
            row = [Fraction(0)] * n  # placeholder, not a conditional law
        transitions.append(row)

    for x, y in product(range(n), repeat=2):
        flow = disconnection[x] * transitions[x][y]
        require(kernel[x][y] == 2 * susceptibility**2 * flow,
                f"spin-current identity at {x}, {y}")
        require(kernel[x][y] == kernel[y][x], f"kernel symmetry at {x}, {y}")
        require(flow == disconnection[y] * transitions[y][x],
                f"detailed balance at {x}, {y}")

    # The row and column at displacement zero vanish by the checks above.
    minors = 0
    for size in range(1, n):
        for indices in combinations(range(1, n), size):
            require(principal_minor(kernel, indices) >= 0, f"minor {indices}")
            minors += 1
    print(f"C{n}, exp(K)={Fraction(a,b)}: {n*n} displacement pairs, "
          f"{n-1} Markov rows, {minors} principal minors passed")


if __name__ == "__main__":
    verify(5, 3, 2)
    verify(6, 2, 1)
