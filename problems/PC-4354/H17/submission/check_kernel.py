"""Finite integer checks for the adjacent-sector link kernel in EXCESS.md.

Run with Python 3.10 or newer, standard library only. No floating point.
The symbolic checks verify the quadratic identities for the row bound.
The iteration tests compare direct sums over allowed insertions with a
separate matrix-product calculation on three finite parent tori. They
do not replace the limiting argument or the marked-path proof.
"""
from fractions import Fraction as Q


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def scalar_checks():
    # Both identities have degree at most four after multiplying by z^2.
    # Equality on five distinct inputs proves polynomial equality.
    for z in range(9, 14):
        gamma2 = z*z - 8*z - 8
        # P_z(t) - z t = 2 t^2 - (z - 4 + 4/z)t + 4 - 4/z + 2/z^2.
        disc = (z*z - 4*z + 4)**2 - 8*(4*z*z - 4*z + 2)
        check(disc == z*z*gamma2, "discriminant")
        # The smaller root is at least the first row sum 4/z.
        excess = (z*z - 4*z - 12)**2 - z*z*gamma2
        check(excess == 96*z + 144, "initial row comparison")
    # Each quadratic and its derivative are nonnegative at the indicated
    # lower endpoint and the leading coefficient is positive. This checks
    # gamma >= 1 and z-4-12/z > 0 on z>=9, and gamma >= z/2 on z>=12.
    check(9**2-8*9-8 == 1 and 2*9-8 > 0, "U >= 18")
    check(9**2-4*9-12 > 0 and 2*9-4 > 0, "sign before squaring")
    check(3*12**2-32*12-32 > 0 and 6*12-32 > 0, "U >= 24")
    print("PASS scalar identities and endpoint signs")


def iterate(side, U, steps=8):
    """Store a translation-invariant iterate as B(v,w)=N[w-v]/den."""
    sites = range(side*side)
    # Row-major site labels, with group operations on coordinates.
    def sub(i, j):
        return ((i//side-j//side) % side)*side + (i%side-j%side) % side

    dist = []
    for i in sites:
        x, y = divmod(i, side)
        dist.append(min(x, side-x) + min(y, side-y))
    nbr = [[y for y in sites if dist[sub(y,x)] == 1] for x in sites]
    check(all(len(row) == 4 for row in nbr), "degree")
    edges = [(x,y) for x in sites for y in nbr[x]]  # both orders
    adj = [int(x in nbr[0]) for x in sites]
    check(steps >= max(dist), "coverage of farthest displacement")
    z = Q(U, 2)
    gamma2 = z*z - 8*z - 8
    N, den = [0]*len(sites), 1
    tested = 0
    for j in range(steps):
        # Capital S and small b are both numerators at this step.
        S, b = sum(N), N[1]
        check(N[0] == 0 and all(N[x] == b for x in nbr[0]), "diagonal or neighbor")
        check(all(N[x] == N[sub(0,x)] for x in sites), "inversion")
        # Compute the first rows of D_0 N, N D_0 and N D_0 N. All arguments
        # in these sums are unrestricted. Exclude collisions separately below.
        left = [sum(N[sub(w,x)] for x in nbr[0]) for w in sites]
        right = [sum(N[y] for y in nbr[w]) for w in sites]
        check(left == right and left[0] == 4*b, "linear move costs")
        triple = [sum(N[x]*left[sub(w,x)] for x in sites) for w in sites]
        check(sum(triple) == 4*S*S, "full cubic matrix product row")

        # Ordered insertions into the endpoint gaps (*,0) and (0,*).
        # The existing endpoint is excluded at both inserted sites.
        first = sum(N[sub(0,y)] for x,y in edges if x != 0 and y != 0)
        last = sum(N[x] for x,y in edges if x != 0 and y != 0)
        check(first == last == 4*(S-b), "endpoint exclusion")

        nxt = [0]*len(sites)
        for w in sites:
            if w == 0:
                continue
            # Direct loop for an internal gap (0,w). Neither old endpoint
            # can be reused, even when the inserted hop is a nearest neighbor.
            direct = sum(N[x]*N[sub(w,y)] for x,y in edges
                         if x != 0 and y != 0 and x != w and y != w)
            formula = triple[w] - 8*b*N[w] + adj[w]*N[w]**2
            check(direct == formula and direct >= 0, ("collision count", side,U,j,w))
            # z=U/2. The next common denominator is U*den^2.
            nxt[w] = 2*den*(adj[w]*den + left[w]) + direct
            tested += 1
        newden = U*den*den
        check(nxt[0] == 0, "diagonal stays zero")
        exact = 8*den**2 + 8*den*(S-b) + 4*S*S - 8*b*S + 4*b*b - triple[0]
        check(sum(nxt) == exact, "exact restricted row without diagonal")
        if j:
            s = Q(S,den)
            upper = 4-4/z+2/(z*z) + (4-4/z)*s + 2*s*s
            check(z*Q(sum(nxt),newden) <= upper, "scalar recursion")
        check(all(nxt[x]*den >= N[x]*newden for x in sites), "entrywise monotonicity")
        check(all(nxt[x] > 0 for x in sites if 0 < dist[x] <= j+1),
              "positive entries along shortest paths")
        N, den = nxt, newden
        b1, row = Q(N[1],den), Q(sum(N),den)
        check(1/z <= b1 and 4*b1 <= row, "nearest-neighbor bound")
        # Compare to the smaller root and to gamma by checking signs first.
        margin = z - 4 + 4/z - 4*row
        check(margin >= 0 and margin**2 >= gamma2, "row sum <= smaller root")
        gap = z - 4 - 4*(row-b1)
        check(gap >= 0 and gap**2 >= gamma2, "endpoint budget")
    check(all(x > 0 for x in N[1:]), "strict off-diagonal positivity")
    print("PASS L", side, "U", U, "steps", steps,
          "internal gaps", tested, "endpoint gaps", 2*steps)
    return tested, 2*steps


if __name__ == "__main__":
    scalar_checks()
    counts = [iterate(L,U) for L in (4,6,8) for U in (18,19,24)]
    print("PASS", len(counts), "runs,", sum(n for n,_ in counts),
          "internal gaps,", sum(n for _,n in counts), "endpoint gaps")
