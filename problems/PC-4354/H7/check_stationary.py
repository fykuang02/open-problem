"""Exact finite check of the mass matrices and Eq. (7) in STRONG.md.

Use one square with four undirected edges, each counted once. This graph
has degree two. Its vertices form (Z/2)^2 with two distinct generators,
so the four real characters have energies -2, 0, 0, 2. There are no extra
periodic edges. We use the graph's own dispersion, not the degree-four band.
The per-mode normalization 1/(2V) is unchanged. The coefficient 1/4 in
j = r - mean_edge(C_xy^2)/4 counts two orientations and two spins on each
edge and is independent of the coordination number. Compute t and y from
the full hopping operator of this graph divided by 2V. In particular the
plaquette support-function factor 1/4 for T_square in Section 4 does not
enter these finite-graph moments.

This is a supplementary test with stationary mixed states. It does not
prove the thermodynamic argument, test the square-lattice free moments,
or replace the local bond identities and the gap certificate.
Python 3.10+, standard library only.
"""
from fractions import Fraction
from itertools import product


V = 4
STATES = range(1 << (2*V))
EDGES = [(x, x ^ step) for x in range(V) for step in (1, 2) if not (x & step)]


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


# Sparse real integer matrices indexed by (row, column).
def add(*terms):
    out = {}
    for scale, matrix in terms:
        for key, value in matrix.items():
            out[key] = out.get(key, 0) + scale*value
    return {key: v for key, v in out.items() if v}


def adj(matrix):
    return {(j, i): v for (i, j), v in matrix.items()}


def mul(left, right):
    rows = {}
    for (i, j), value in right.items():
        rows.setdefault(i, []).append((j, value))
    out = {}
    for (i, k), a in left.items():
        for j, b in rows.get(k, []):
            out[i, j] = out.get((i, j), 0) + a*b
    return {key: v for key, v in out.items() if v}


def comm(left, right):
    return add((1, mul(left, right)), (-1, mul(right, left)))


def site_fields():
    # The low bit of each mode label is the spin.
    c = []
    for i in range(2*V):
        c.append({(s ^ (1 << i), s): (-1)**(s & ((1 << i)-1)).bit_count()
                  for s in STATES if (s >> i) & 1})
    n = [mul(adj(op), op) for op in c]
    B = [mul(n[i ^ 1], op) for i, op in enumerate(c)]
    return c, B


def graph_hopping(left, right, edge):
    x, y = edge
    return add(*[(1, mul(adj(left[2*i+spin]), right[2*j+spin]))
                 for i, j in ((x, y), (y, x)) for spin in (0, 1)])


def field(ops, k, spin):
    # Omit 1/sqrt(V) here. Divide every two-field expectation by V.
    return add(*[((-1)**(k & x).bit_count(), ops[2*x+spin]) for x in range(V)])


def run():
    require(len(EDGES) == 4 and all(sum(x in edge for edge in EDGES) == 2
                                    for x in range(V)), "graph")
    c, B = site_fields()
    bonds = [graph_hopping(c, c, edge) for edge in EDGES]
    T = add(*[(-1, op) for op in bonds])
    Y = add(*[(-1, graph_hopping(c, B, edge)) for edge in EDGES])
    D = {(s, s): sum((s >> (2*x)) & 3 == 3 for x in range(V)) for s in STATES}
    H = add((1, T), (8, D))
    eye = {(s, s): 1 for s in STATES}
    # H^2 - 7H + 29I = (H - 7I/2)^2 + 67I/4 is strictly positive.
    W = add((1, mul(H, H)), (-7, H), (29, eye))
    require(adj(H) == H and not comm(H, W), "Hamiltonian and weight")

    entries = 0
    for number in range(2*V+1):
        rho = {(i, j): v for (i, j), v in W.items()
               if i.bit_count() == number and j.bit_count() == number}
        norm = sum(rho.get((s, s), 0) for s in STATES)
        require(norm > 0 and adj(rho) == rho and not comm(rho, H), ("state", number))

        def av(matrix):
            return Fraction(sum(v*rho.get((j, i), 0) for (i, j), v in matrix.items()), norm)

        r = Fraction(number, 2*V)
        d = av(D)/V
        t = av(T)/(2*V)
        y = av(Y)/(2*V)
        j = r - sum(av(mul(op, op)) for op in bonds)/(4*len(bonds))
        sums = [0]*6
        for k, spin in product(range(V), range(2)):
            C, G = field(c, k, spin), field(B, k, spin)
            eps = -2 + 2*k.bit_count()
            require(not add((1, comm(H, C)), (eps, C), (8, G)), "dispersion")
            n = av(mul(adj(C), C))/V
            ell = av(mul(adj(C), G))/V
            z = av(mul(adj(G), G))/V
            w = av(mul(adj(G), comm(H, G)))/V
            sums = [a+b for a, b in zip(sums, [n, ell, z, eps*n, eps*ell, w], strict=True)]
            for sign in (-1, 1):
                if sign < 0:
                    ops = [C, G]
                    a, b, h = n, ell, z
                    last = w
                else:
                    ops = [adj(C), adj(G)]
                    a, b, h = 1-n, r-ell, r-z
                    last = w-t+8*r+2*y+eps*j
                cross = sign*(eps*b+8*h)
                masses = [a, b, b, h]
                energies = [sign*(eps*a+8*b), cross, cross, last]
                for idx, (left, right) in enumerate(product(ops, repeat=2)):
                    key = (number, k, spin, sign, idx)
                    mass = av(mul(adj(left), right))/V
                    energy = av(mul(adj(left), comm(H, right)))/V
                    require(mass == masses[idx], ("mass", key, mass, masses[idx]))
                    require(energy == energies[idx], ("energy", key, energy, energies[idx]))
                    entries += 2
        require(sums == [2*V*v for v in (r, d, d, t, y, -2*y-8*d)], ("averages", number))
    require(entries == 1152, "coverage")
    print("PASS stationary square, degree 2, sectors 0..8, mass and energy entries", entries)


if __name__ == "__main__":
    run()
