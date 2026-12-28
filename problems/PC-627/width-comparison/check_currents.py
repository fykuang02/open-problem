"""Independent finite-current checks for PC-627. Run python -I -B -OO on this file."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import runpy


BASE = Path(__file__).resolve().parent


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def independent_currents():
    """Calculate actual disconnected current pairs via the component of root 0.

    For S and parity B let Z_S(B) be the integer sum over spins with insertion B
    and edge factors 2**J for equal spins, 1 otherwise. Z is the current
    source partition function multiplied by 2**|S| exp(sum_S K). Thus products
    Z_S(B)Z_S(C) acquire 2**sum_cut(J) on joining two induced subgraphs with
    no occupied crossing edges. All introduced scalings cancel in the ratio.
    """
    points = list(product(range(3), range(2), range(2)))
    n = len(points)
    full = (1 << n)-1
    vertices = {s: [u for u in range(n) if s & (1 << u)] for s in range(full+1)}
    def diff(x, y):
        return points.index(tuple((a-b)%m for a,b,m in zip(points[x],points[y],(3,2,2))))
    offsets = [[diff(x,y) for y in range(n)] for x in range(n)]
    edges = [((1 << x) | (1 << offsets[x][a]), j)
             for x in range(n) for a,j in ((4,1),(2,2),(1,3))]
    inside = [sum(j for mask,j in edges if mask & s == mask) for s in range(full+1)]
    def translate(s, u):
        return sum(1 << offsets[x][u] for x in vertices[s])
    Z, connected = {}, {}
    for s in range(1, full+1, 2):
        # High-temperature parity expansion, independent of spin enumeration.
        coeff = {0: 1}
        m = 0
        for mask,j in edges:
            if s & mask != mask:
                continue
            m += 1
            r = 1 << j
            nxt = {}
            for b,t in coeff.items():
                nxt[b] = nxt.get(b, 0)+(r+1)*t
                nxt[b^mask] = nxt.get(b^mask, 0)+(r-1)*t
            coeff = nxt
        Z[s] = {}
        for u in vertices[s]:
            val, rem = divmod(coeff.get(1 ^ (1 << u), 0) << len(vertices[s]), 1 << m)
            check(rem == 0, "integrality")
            Z[s][u] = val
    for s in range(1, full+1, 2):
        # Pairs of currents with sources (0,u) and empty, connected on S.
        c = {u: t*Z[s][0] for u,t in Z[s].items()}
        rest = s ^ 1
        while rest:
            block = s ^ rest
            t = Z[translate(rest,vertices[rest][0])][0]
            factor = (t*t) << (inside[s]-inside[rest]-inside[block])
            for u,v in connected[block].items():
                c[u] -= v*factor
            rest = (rest-1) & (s ^ 1)
        check(min(c.values()) >= 0, "positive connected weights")
        connected[s] = c
    check(len(connected) == 2048, "all rooted subsets")
    D = [[0]*n for _ in points]
    for block,c in connected.items():
        rest = full ^ block
        if not any(c.values()):
            continue
        for x in vertices[rest]:
            z = Z[translate(rest,x)]
            factor = z[0] << (inside[full]-inside[rest]-inside[block])
            for v in vertices[rest]:
                w = factor*z[offsets[v][x]]
                for u,t in c.items():
                    D[x][offsets[v][u]] += w*t
    denom = sum(Z[full].values())**2
    lib = runpy.run_path(str(BASE/"check_spatial.py"))
    s,p,H,gradient,gamma = lib["torus"]()
    A,P,_,_ = lib["displacement"](s,p,H)
    check(s == Q(sum(Z[full].values()),Z[full][0]), "susceptibility")
    for y in range(n):
        check(p[y] == Q(Z[full][y],sum(Z[full].values())), "offset law")
        for x in range(1,n):
            ap = Q(D[x][y]+D[x][offsets[0][y]],2*denom)
            check(2*s*s*ap == H[x][y], "switching")
            if y:
                check(ap == A[x]*P[x][y], "conditioned kernel")
    for x in range(1,n):
        check(A[x] == Q(sum(D[x]),denom), "disconnection")
    print("PASS  2048 rooted induced subsets, 12 offset masses, 11 disconnection probabilities, 121 conditional kernel entries")


if __name__ == "__main__":
    independent_currents()
