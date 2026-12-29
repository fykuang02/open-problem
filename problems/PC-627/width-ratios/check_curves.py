"""Exact finite-graph checks for curves.md, Sections 1 and 2.

Run with Python 3.10+ and no dependencies. The two-axis 3 x 3 torus
tests the dimension-independent finite-graph argument. The code sums
all spins on every induced subgraph. A component recursion separately
extracts the law and first two factorial count moments of the marked
component, with no current truncation. It does not test a bulk limit,
the thermal bounds, or critical universality.
"""
from fractions import Fraction as Q
from itertools import product


LENGTH = 3
SIZE = LENGTH**2
FULL = (1 << SIZE) - 1
ROOT = 0
AXES = range(2)
SITES = range(SIZE)
NEIGHBOR = (1, LENGTH)
BONDS = (
    tuple((x, x - x % LENGTH + (x + 1) % LENGTH) for x in SITES),
    tuple((x, (x + LENGTH) % SIZE) for x in SITES),
)


def require(condition, context):
    if not condition:
        raise AssertionError(context)


def induced_spins(mask, ratios):
    """Integer spin sums, including derivatives of the unscaled sums.

    Fix exp(K_j)=p_j/q_j at the evaluation point. Multiply each
    normalized spin sum on U by (2 prod_j p_j q_j)^|U|. This factor
    stays constant during differentiation and multiplies over splits.
    """
    vertices = [x for x in SITES if mask & (1 << x)]
    edges = [[(x, y) for x, y in bonds if x in vertices and y in vertices]
             for bonds in BONDS]
    n = len(vertices)
    weight = [{e: p**(n+e) * q**(n-e) for e in range(-n, n+1)}
              for p, q in ratios]
    z, dz, ddz = 0, [0, 0], [[0, 0], [0, 0]]
    # U[a] is the unnormalized spin sum of sigma_a S on this subset.
    u, du, ddu = [0]*SIZE, [[0]*SIZE for _ in AXES], [[0, 0], [0, 0]]
    pair = [[0]*SIZE for _ in SITES]
    direct, pair_root, total = [0, 0], [0, 0], 0
    spin = [0]*SIZE
    for signs in product((-1, 1), repeat=n):
        for x, sign in zip(vertices, signs):
            spin[x] = sign
        mag = sum(signs)
        energy = [sum(spin[x]*spin[y] for x, y in es) for es in edges]
        w = weight[0][energy[0]] * weight[1][energy[1]]
        z += w
        for a in vertices:
            u[a] += w * spin[a] * mag
            for b in vertices:
                pair[a][b] += w * spin[a] * spin[b]
        for i in AXES:
            dw = w * energy[i]
            dz[i] += dw
            for a in vertices:
                du[i][a] += dw * spin[a] * mag
            for j in AXES:
                ddz[i][j] += dw * energy[j]
                ddu[i][j] += dw * energy[j] * spin[ROOT] * mag
            if mask == FULL:
                val = w * spin[ROOT] * spin[NEIGHBOR[i]]
                pair_root[i] += val
                direct[i] += val * mag**2
        total += w * mag**2
    return z, dz, ddz, u, du, ddu, pair, direct, pair_root, total


def times(f, g):
    """Value, first derivative and second derivative of a product."""
    return (f[0]*g[0], f[1]*g[0] + f[0]*g[1],
            f[2]*g[0] + 2*f[1]*g[1] + f[0]*g[2])


def components(data, j):
    """Z_D U_D(root) = sum_C connected_C Z_(D without C)^2.

    C runs over all subsets containing the root. The first two
    derivatives of connected_C yield the N_j/K_j and
    N_j(N_j-1)/K_j^2 weighted sums, including all internal copies.
    """
    vacuum, connected = {}, {}
    for d, row in enumerate(data):
        z, dz, ddz, u, du, ddu = row[:6]
        part = z, dz[j], ddz[j][j]
        vacuum[d] = times(part, part)
        if not (d & 1):
            continue
        joint = times(part, (u[ROOT], du[j][ROOT], ddu[j][j]))
        c = (d-1) & d
        while c:
            if c & 1:
                removed = times(connected[c], vacuum[d ^ c])
                joint = tuple(x-y for x, y in zip(joint, removed))
            c = (c-1) & d
        require(min(joint) >= 0, ("negative component mass", d, j))
        if joint[0] == 0:
            require(joint == (0, 0, 0), ("zero component", d, j))
        connected[d] = joint
    return connected


def local(row, j):
    """Return mean bond sum, its derivative, and sum of pairing terms."""
    z, dz, ddz, _, _, _, pairs = row[:7]
    mean = Q(dz[j], z)
    variance = Q(ddz[j][j], z) - mean**2
    wick = sum(pairs[x][p]*pairs[y][q] + pairs[x][q]*pairs[y][p]
               for x, y in BONDS[j] for p, q in BONDS[j])
    return mean, variance, Q(wick, z*z)


def check(ratios):
    data = [induced_spins(mask, ratios) for mask in range(FULL+1)]
    z, dz, ddz, u, du, ddu, pair, direct, rootpair, total = data[FULL]
    s = Q(u[ROOT], z)
    ds = [(du[i][ROOT] - s*dz[i])/z for i in AXES]
    dds = [[(ddu[i][j] - ds[i]*dz[j] - ds[j]*dz[i] - s*ddz[i][j])/z
            for j in AXES] for i in AXES]
    for i in AXES:
        require(ds[i] == Q(direct[i]*z - rootpair[i]*total, z*z),
                ("direct spin covariance", i))
    counts, negatives = [], 0
    for j in AXES:
        connected = components(data, j)
        norm = z * u[ROOT]
        mean, var, pairing = local(data[FULL], j)
        # All arrays sum the unconditioned one-component law. The second
        # score expression subtracts the exactly known E[N_j]/K_j^2.
        prob = en = el = el2_corrected = edelta_prime = Q(0)
        losses = [[0]*SIZE for _ in SITES]
        ey, ey2, eyl, ehprime = [[Q(0), Q(0)] for _ in range(4)]
        for c, (m, m1, m2) in connected.items():
            if not m:
                continue
            row = data[FULL ^ c]
            h, dh, _, uh, duh, _, pairs_h = row[:7]
            mean_h, var_h, pairing_h = local(row, j)
            delta = mean - mean_h
            ddelta = var - var_h
            require(delta >= 0 and ddelta <= pairing-pairing_h,
                    ("deleted-domain derivative", c, j))
            mass = Q(m*h*h, norm)
            n, n2 = Q(m1, m), Q(m2, m)
            shift = 2*delta + ds[j]/s
            score = n - shift
            prob += mass
            en += mass*n
            el += mass*score
            el2_corrected += mass*(n2 - 2*shift*n + shift**2)
            edelta_prime += mass*ddelta
            for x in SITES:
                for y in SITES:
                    losses[x][y] += m*h*pairs_h[x][y]
            for i, a in enumerate(NEIGHBOR):
                y = Q(uh[a], h)/s
                hprime = Q(duh[j][a]*h - uh[a]*dh[j], h*h)
                require(0 <= y <= 1 and hprime >= 0, ("GKS", c, i, j))
                ey[i] += mass*y
                ey2[i] += mass*y*y
                eyl[i] += mass*y*score
                ehprime[i] += mass*hprime
        counts.append(sum(m > 0 for m, _, _ in connected.values()))
        require(prob == 1 and en == 2*s and el == 0, ("score mean", j))
        for x in SITES:
            for y in SITES:
                loss = Q(pair[x][y], z) - Q(losses[x][y], norm)
                bound = Q(pair[ROOT][x]+pair[ROOT][y], 2*z)
                require(0 <= loss <= bound, ("(3)", j, x, y))
                if x == y:
                    require(loss == bound, ("diagonal", x))
        logdd = dds[j][j]/s - (ds[j]/s)**2
        require(el2_corrected == 2*edelta_prime + logdd, ("(2)", j))
        require(edelta_prime <= 4*s*s and el2_corrected <= 12*s*s,
                ("(4)", j))
        p, q = ratios[j]
        # log(p/q) <= (p-q)/q gives a smaller rational right side
        # for the variance and Cauchy tests at these specific inputs.
        correction_lower = 2*s*Q(q, p-q)
        t = Q(p*p-q*q, p*p+q*q)
        g = Q(rootpair[j], z)
        cj = (1+t*t-2*g*t)/(1+t)
        for i in AXES:
            a = ds[i]/(2*s*s)
            require(a == ey[i] and 0 < a <= 1, ("reweighting", i, j))
            require(dds[i][j] == 2*s*ds[j]*a + 2*s*ehprime[i]
                    + 2*s*s*eyl[i], ("differentiated reweighting", i, j))
            require(eyl[i]**2 <= (ey2[i]-a*a)*(el2_corrected+correction_lower),
                    ("Cauchy", i, j))
            require(dds[i][j] <= 4*s*cj*ds[i], ("upper (1)", i, j))
            require(dds[i][j] != 0, ("strict sign", i, j))
            negatives += int(dds[i][j] < 0)
            deficit = max(Q(0), ds[i]*ds[j]/s - dds[i][j])
            require(deficit**2 <= 4*s**4*a*(1-a)*(12*s*s+correction_lower),
                    ("lower (1)", i, j))
    return counts, negatives


if __name__ == "__main__":
    total_negative = 0
    for case in (((6, 5), (7, 6)), ((3, 2), (5, 4)), ((2, 1), (7, 4))):
        counts, negatives = check(case)
        require(negatives == {6: 0, 3: 2, 2: 4}[case[0][0]], "Hessian signs")
        print(f"exp(K)={case}  component sets={counts}  negative entries={negatives}")
        total_negative += negatives
    require(0 < total_negative < 12, "both signs must occur")
    print("PASS: exact 3 x 3 torus checks of curves.md Sections 1 and 2")
