"""Exact finite certificates for the directional derivative comparison.

Run python -B check.py, Python >=3.10, standard library only.
No external data. No floating point. The analytical inequalities are in proof.md.
"""
from fractions import Fraction as F
from itertools import product
from math import prod


def check(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


O, X, Y, Z = (0, 0, 0), (1, 0, 0), (0, 1, 0), (-1, 0, 0)
L, H = (3, 2), (8, 5)  # agreement / disagreement integer weights
D = F(278, 10000)
GMIN = (F(6042, 100000), F(5988, 100000))
GOAL = (F(4425, 10**6), F(1331, 10**6))
TANGENT = F(3, 5)


def distance(a, b=O):
    return sum(abs(i-j) for i, j in zip(a, b))


V = {h for h in product(range(-3, 4), repeat=3) if distance(h) <= 3}
check(len(V) == 63, "ball")
arms = sorted(v for v in V if distance(v) == 1)
middle = sorted(v for v in V if distance(v) == 2)
outer = sorted(v for v in V if distance(v) == 3)
check([len(l) for l in (arms, middle, outer)] == [6, 18, 38], "shells")


def field_sites(P):
    W = [v for v in sorted(V-P) for a in P if distance(a, v) == 1]
    check(len(W) == len(set(W)) == 4*len(P)+2 and X in W and Y in W, "pin star")
    return W


def odd_trace(basis, v, high):
    """Two unnormalized weights conditional on the negative bits in basis."""
    mask = sum(1 << j for j, a in enumerate(basis) if distance(v, a) == 1)
    deg = mask.bit_count()
    if high and v in outer:
        deg = 6  # off-ball spins fixed plus
    a, b = H if high else L
    table = []
    for minus in range(mask.bit_count()+1):
        u, w = a**(deg-minus)*b**minus, b**(deg-minus)*a**minus
        table.append((u+w, u-w, u, w))
    return mask, table


def free_pair(removed):
    """All edges in the free punctured ball carry r=3/2."""
    basis = [a for a in middle if a not in removed]
    check(O in removed and not ({X,Y} & removed), "deletion")
    tx, ty = (odd_trace(basis, v, False) for v in (X, Y))
    rest = [odd_trace(basis, v, False) for v in arms+outer
            if v not in removed and v not in (X, Y)]
    total = corr = 0
    for b in range(1 << len(basis)):
        w = prod(t[(m & b).bit_count()][0] for m, t in rest)
        u = tx[1][(tx[0] & b).bit_count()]
        v = ty[1][(ty[0] & b).bit_count()]
        total += w*u[0]*v[0]
        corr += w*u[1]*v[1]
    return F(corr, total)


def shell_sums():
    """Group by the six arm counts and negative signs exposed to the second pin."""
    data = {v: odd_trace(middle, v, True) for v in arms+outer}
    rim = [data[v] for v in outer]
    masks = [data[v][0] for v in arms]
    tail = data[Z][0]
    check(all(m.bit_count() == 5 for m in masks), "inner degrees")
    check(sum(m.bit_count() for m, t in rim) == 78, "rim degrees")
    groups = {}
    for b in range(1 << 18):
        w = prod(t[(m & b).bit_count()][0] for m, t in rim)
        key = (tuple((m & b).bit_count() for m in masks), b & tail)
        groups[key] = groups.get(key, 0)+w
    check(sum(groups.values()) > 0, "positive outer sum")
    return groups, {v: data[v][1] for v in arms}


def upper(P, groups, tables):
    """A and X are divided by the common product of field coshes."""
    W = field_sites(P)
    others = [w for w in W if w not in (X, Y)]
    pairs = [(X, Y)] + [(a, w) for w in others for a in (X, Y)]
    count = {pair: 0 for pair in pairs}
    total = cosh_num = signed_num = five_num = 0
    for (counts, tail), rim in groups.items():
        local = {v: tables[v][i] for v, i in zip(arms, counts) if v not in P}
        for a in W:
            if a not in local:
                sign = -1 if tail & (1 << middle.index(a)) else 1
                local[a] = (1, sign, (1+sign)//2, (1-sign)//2)
        weight = rim*prod(t[0] for t in local.values())
        total += weight
        for a, b in pairs:
            i, j = local[a], local[b]
            count[a, b] += (weight//(i[0]*j[0]))*i[1]*j[1]
        u, v = local[X][2:]
        for h, l, a, b in ((8, 5, 3, 2), (5, 8, 2, 3)):
            t = rim*prod(h*local[w][2]+l*local[w][3] for w in W if w != X)
            cosh_num += t*(a*u+b*v)
            signed_num += (1 if h > l else -1)*t*(a*u-b*v)
            if len(P) == 1:
                five_num += t*(u+v)
    if len(P) == 1:
        five = F(five_num**2, 4*total**2*40**5)
        check(five < F(2055,1000), "five-field normalizer")
        print("ceil(1e9 * five-field normalizer squared)", ceil9(five))
    scale = F(2**(len(W)-1), total*5*13**(len(W)-1))
    return scale*cosh_num, scale*signed_num, {e:F(c,total) for e,c in count.items()}


def floor9(x):
    return x*10**9//1


def ceil9(x):
    return -floor9(-x)


def certify(k, a, signed, q):
    g, goal = GMIN[k], GOAL[k]
    n = (6,10)[k]
    m = TANGENT
    tx, ty = F(1,5), F(3,13)
    # (A+X)(5A-X) <= coshes^2 * (c*A_norm + e*X_norm)^2 / den.
    c, e = 5+2*m, 2-m
    den = (1+m)*(5-m)
    wxy = (c*tx+e)*ty
    wx, wy = wxy, (c+e*tx)*ty**2
    base = c*a + e*signed
    scale = F(25,24)*F(169,160)**(n-1)
    bonus = (n-2)*F(9,160)*D
    others = [w for v,w in q if v == X and w != Y]
    check(len(others) == n-2, "other arms")
    # The same affine expression is used all the way to g=1.
    def envelope(u):
        val = base - wxy*(q[X,Y]-u)
        for w in others:
            p, r = q[X,w], q[Y,w]
            check(p > 0 and r > 0, "positive pair caps")
            val -= min(wx/r, wy/p)*(p*r-u+D)
        return val
    for s in (g, F(1)):
        z = envelope(s)
        check(z > 0 and s+bonus > 0, "positive majorant")
        bound = (s+bonus)*den/(scale*z*z)
        print("  g =",s,"floor(1e9 * response lower bound)",floor9(bound))
        check(bound > goal, "endpoint response")
        if s == g:
            check(bound < goal + F(1,10**6), "expected tighter target to fail")
            check((s+bonus)*den < goal*scale*base**2, "missing pair corrections")
            print("  without pair corrections or raising target by 1e-6: insufficient")


def main():
    check(F(572,10000) > D*F(2055,1000), "secondary covariance")
    groups, tables = shell_sums()
    for k, P in enumerate(({O}, {O, Z})):
        p = free_pair(P)
        check(p > GMIN[k], "free lower bound")
        others = set(field_sites(P))-{X,Y}
        corners = [free_pair(P|{w}) for w in sorted(others)]
        check(min(corners) > F(572,10000), "secondary free lower bound")
        print("pins",len(P),"floors at 1e9 for g and smallest deletion",floor9(p),floor9(min(corners)))
        data = upper(P, groups, tables)
        certify(k, *data)
    a,b=GOAL
    loss = F(3,8)*(1-F(1,2-F(1,3)))
    check(loss == F(3,20) and a-loss*b > 0, "regression")
    result = a + (1-loss)*b
    check(result > F(1,180) > 5*F(736,711555), "directional gain")
    print("PASS local coefficients",a,b,"and directional sum",result,"> 1/180")


if __name__ == "__main__":
    main()
