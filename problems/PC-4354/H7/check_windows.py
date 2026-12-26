"""Integer checks for the H7 momentum-window trial states. Python 3.10+.

Test every matrix unit c_i^* c_j separately, with spectator coefficients
allowed to be arbitrary even down-spin operators. The Fock tests are finite.
The ratio and scalar error certificates are polynomial identities and
rational comparisons. No floating point, optimization, or external modules.
This file does not verify the limiting argument, the shell estimate or
the spectrum of a physical lattice.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


# Sparse signed partial permutations A: column -> (row, integer entry).
# Products and transposes here only involve such permutations. Sums are
# ordinary sparse integer matrices indexed by (row,column).
def adj(a):
    result = {y: (x, v) for x, (y, v) in a.items()}
    check(len(a) == len(result), "not a partial permutation")
    return result


def mul(a, b):
    return {x: (a[y][0], v*a[y][1]) for x, (y, v) in b.items() if y in a}


def accumulate(total, a, scale=1):
    for x, (y, entry) in a.items():
        k = (y, x)
        total[k] = total.get(k, 0) + scale*entry
        if total[k] == 0:
            del total[k]


def diag(vals):
    return {x: (x, value) for x, value in enumerate(vals) if value}


def choose(u, v):
    # At G=0 the binomial with top index G-1 acts on the zero block.
    return comb(u, v) if u >= v >= 0 else 0


def fock(n, window):
    states = range(1 << n)
    m = len(window)
    mask = sum(1 << i for i in window)
    eye = diag([1]*len(states))
    ann = []
    for i in range(n):
        op = {}
        for x in states:
            if (x >> i) & 1:
                op[x] = x ^ (1 << i), (-1)**((x & ((1 << i)-1)).bit_count())
        ann.append(op)
    cre = [adj(c) for c in ann]
    ncomm = nblock = cross = outside_mix = 0
    for i, j in product(range(n), repeat=2):
        test = {}
        accumulate(test, mul(ann[i], cre[j]))
        accumulate(test, mul(cre[j], ann[i]))
        accumulate(test, eye, -int(i == j))
        check(not test, "CAR")
        # For H containing K_ij c_i^* c_j, the coefficient of K_ij
        # in B_- is 1_{i in W} c_i^* c_j. For B_+ it is
        # 1_{j in W} c_j c_i^*. Thus B_+ + B_-^* = Tr_W K for K=K^*.
        # Only after summing K may one drop the trace, using fixed N_down.
        bp = mul(ann[j], cre[i]) if j in window else {}
        bm_reversed = mul(cre[j], ann[i]) if j in window else {}
        test = {}
        accumulate(test, bp)
        accumulate(test, adj(bm_reversed))
        accumulate(test, eye, -int(i == j and j in window))
        check(not test, "addition sign and trace")

    for sign, modes in ((-1, ann), (1, cre)):
        def string(indices):
            op = eye
            for k in indices:
                op = mul(op, modes[k])
            return op

        g = [(x & mask).bit_count() for x in states]
        if sign > 0:
            g = [m-v for v in g]
        for q in range(1, m+1):
            strings = [(s, string(s)) for s in combinations(window, q)]
            mass = diag([choose(v, q) for v in g])
            picker = diag([choose(v-1, q-1) for v in g])
            test = {}
            for _, op in strings:
                accumulate(test, mul(adj(op), op))
            accumulate(test, mass, -1)
            check(not test, "sum C_S^* C_S")
            for i, j in product(range(n), repeat=2):
                hopping = mul(cre[i], ann[j])
                # [c_i^* c_j, C_k] = sign * delta_{k,r} C_t.
                r, t = (i, j) if sign < 0 else (j, i)
                replaced = {}
                channel = {}
                for indices, op in strings:
                    change = {}
                    if r in indices:
                        # Keep the order, including repeated mode indices.
                        change = string(tuple(t if k == r else k for k in indices))
                    test = {}
                    accumulate(test, mul(hopping, op))
                    accumulate(test, mul(op, hopping), -1)
                    accumulate(test, change, -sign)
                    check(not test, "signed commutator with a q-string")
                    accumulate(replaced, mul(adj(op), change))
                    accumulate(channel, mul(adj(op), mul(hopping, op)))
                    ncomm += 1
                if r in window and t not in window and replaced:
                    outside_mix += 1
                b = mul(adj(modes[r]), modes[t]) if r in window else {}
                accumulate(replaced, mul(picker, b), -1)
                check(not replaced, "binom(G-1,q-1) B_s on the left")
                # An independent check without commuting the normalization
                # through H. Both f factors have been cleared from the
                # identity. For a crossing g -> g+1 the coefficient is
                # M(g) before normalization, sqrt(M(g)/M(g+1)) after it.
                inside = int(i in window) + int(j in window)
                if inside == 0:
                    accumulate(channel, mul(mass, hopping), -1)
                elif inside == 2:
                    keep = diag([choose(v-1, q) for v in g])
                    accumulate(channel, mul(keep, hopping), -1)
                    if sign > 0 and i == j:
                        accumulate(channel, picker, -1)
                else:
                    both = {}
                    for x, (y, entry) in hopping.items():
                        check(abs(g[x]-g[y]) == 1, "crossing bandwidth")
                        factor = choose(min(g[x], g[y]), q)
                        if factor:
                            both[x] = y, factor*entry
                            cross += 1
                    accumulate(channel, both, -1)
                check(not channel, "direct trial channel on c_i^* c_j")
                nblock += 1
    check(cross > 0 and outside_mix > 0, "cross-window coverage")
    print("Fock dimension", len(states), "window", window, "q=1..", m)
    print("commutators", ncomm, "channel identities", nblock,
          "crossing entries", cross, "nonzero outside replacements", outside_mix)


def ratios():
    # For G=k, M(k)=binom(k,q), cancel factorials to get
    # k M(k-1)=(k-q) M(k) and k binom(k-1,q-1)=q M(k).
    # Check also by Pascal recurrences independent of factorials.
    prev = [1]
    count = 0
    for k in range(1, 257):
        row = [1] + [prev[j-1]+prev[j] for j in range(1, k)] + [1]
        for q in range(1, k+1):
            keep = prev[q] if q < k else 0
            check(k*keep == (k-q)*row[q], "adjacent mass ratio")
            check(k*prev[q-1] == q*row[q], "picker ratio")
            count += 1
        prev = row
    print("Pascal ratio pairs", count)

    # x=q/k and r=sqrt(1-x). After clearing denominators the displayed
    # identities have degree at most four in r. Five distinct integer
    # arguments certify each polynomial identically, hence also for the
    # irrational ratios occurring in the actual channel.
    for r in range(5):
        x = 1-r*r
        check((1-r)*(1+r) == x, "first-order ratio")
        check((2-2*r-x)*(1+r)**2 == x*x, "direct remainder")
        check((r*r+1-2*r)*(1+r)**2 == x*x, "symmetrized remainder")
    # For 0 <= r <= 1, 1-r-x/2 = x^2 / (2(1+r)^2) <= x^2/2.
    # For x <= 1/2, r >= 1/2, hence |1/r-1| <= 2x and
    # (r+1/r)/2 - 1 = x^2 / (2 r (1+r)^2) <= x^2.
    low = Q(1, 2)
    check(1-Q(1, 2) >= low**2 and 2*low*(1+low)**2 >= 1, "lower ratios")
    # alpha <= 1/32, q/m <= 3/16. If the two G blocks are in the
    # localized support, k/m >= nu_s-2 alpha. Choose k the larger G.
    # |q/k - q/(m nu_s)| <= d alpha q/m with d=2/(min(k/m)*min(nu_s)).
    filling = min(Q(7, 16), Q(9, 16))
    floor = filling-2*Q(1, 32)
    d = 2/(floor*filling)
    check(floor == Q(3, 8) and Q(3, 16)/floor <= Q(1, 2), "support")
    check(d == Q(256, 21) and d < 13, "flattening ratio")
    # Direct formula, each sign. The window-window and each oriented
    # crossing operator have norm <= m in the centered interaction.
    # For an inside term the scalar error is <= d alpha q/m. Each
    # crossing contributes <= (d alpha q/m + (q/(m floor))^2)/2.
    # Divide by q and sum both signs. This omits the separate IMS error.
    check(4*d < 52 and 2/floor**2 < 16, "two-branch direct error")
    print("direct interaction error / q <= U*(52*alpha + 16*q/m)")


if __name__ == "__main__":
    fock(6, (0, 1, 3, 5))
    fock(7, (0, 2, 3, 4, 6))
    ratios()
    print("PASS finite CAR, channel and scalar checks")
