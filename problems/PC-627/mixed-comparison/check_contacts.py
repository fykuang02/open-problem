"""Exact checks for contacts.md and the discrete identities of obstruction.md."""
from itertools import product
from fractions import Fraction as F
from math import prod


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def positive(H):
    """Rational Schur complements, including rank-deficient matrices."""
    while H:
        check(all(H[i][j] == H[j][i] for i, j in product(range(len(H)), repeat=2)), "symmetry")
        h = H[0][0]
        if h == 0:
            check(not any(H[0]), "null row")
            H = [r[1:] for r in H[1:]]
        else:
            check(h > 0, "positive pivot")
            H = [[u-r[0]*v/h for u, v in zip(r[1:], H[0][1:])] for r in H[1:]]


def contact(n, edges):
    X = range(n)
    states = [(z, prod(w if z[i] == z[j] else 1 for i, j, w in edges))
              for z in product((-1, 1), repeat=n) if z[0] == 1]
    total = sum(w for _, w in states)

    def corr(*indices):
        return F(sum(w*prod(z[i] for i in indices) for z, w in states), total)

    row = [corr(0, i) for i in X]
    G = [[corr(i, j) for j in X] for i in X]
    s = sum(row)
    check(all(sum(u) == s for u in G), "transitivity")
    p = [v/s for v in row]
    for b in range(1, n):
        g = row[b]
        d = [[(corr(0, b, i, j)-g*G[i][j])/(row[i]*row[j]) for j in X] for i in X]
        a2 = (1-g*g)/(4*g)
        q = (1-g)/(1+g)
        check(a2*(1-q*q) == q, "normalization")
        check(all(d[0][i]+d[b][i] == d[0][b] == 4*a2 for i in X), "diameter")
        t = [1-(G[b][i]/row[i]-g)/(2*a2) for i in X]
        check(sum(u*v for u, v in zip(p,t)) == q, "projected mean")
        B = [[1-d[i][j]/(2*a2)-t[i]*t[j] for j in X] for i in X]
        positive(B)
        # Keep transverse lengths squared. Cauchy bounds avoid roundoff.
        for i, j in product(X, repeat=2):
            check(B[i][j]**2 <= B[i][i]*B[j][j], "transverse bound")
            check(d[i][j] == a2*((t[i]-t[j])**2+B[i][i]+B[j][j]-2*B[i][j]), "split")
        A = sum(p[i]*p[j]*d[i][j] for i, j in product(X, repeat=2))/2
        red = sum(p[i]*p[j]*B[i][j] for i, j in product(X, repeat=2))
        check(A == q-a2*red and 0 < A <= q, "directional total")
        var = sum(p[i]*(t[i]-q)**2 for i in X)
        check(4*a2**2*s*var == sum((G[b][i]-row[i])**2/row[i] for i in X), "translation")
    print("roots", n-1, "ordered comparisons", (n-1)*n*n)


def arrays():
    # Test the discrete algebra at one positive symmetric row on a 5^3 torus.
    # The row is prescribed, not a numerical solution to the ODE.
    X = list(product(range(5), repeat=3))
    zero = X[0]
    def sub(x, y):
        return tuple((a-b) % 5 for a, b in zip(x,y))

    def radius(x):
        return sum(min(a,5-a) for a in x)

    E = [x for x in X if radius(x)==1]
    G = {x:F(9,31)**radius(x) for x in X}
    s = sum(G.values())
    check(s == F(41,31)**6, "synthetic square level")
    kG = {x:sum(G[sub(x,h)] for h in E)/6 for x in X}
    gg = {x:sum(G[y]*G[sub(x,y)] for y in X) for x in X}
    C = gg[E[0]]
    deriv = {x:sum(gg[sub(x,h)] for h in E)/6 for x in X}
    check(deriv[zero]==C, "mass adjustment")
    deriv[zero] = F(0)
    check(sum(deriv.values())==s*s-C and C<=s*s/6, "total")
    P = {h:{x:(gg[sub(x,h)]+gg[sub(h, sub(zero,x))])/(2*(s*s-C))
            for x in X[1:]} for h in E}
    check(all(sum(u.values())==1 for u in P.values()), "row sums")
    for x in X[1:]:
        check(sum(P[h][x] for h in E)/6 == deriv[x]/(s*s-C), "forward law")
    for factor in (F(1), F(31,41)**3):
        a = factor*(1-C/s**2)
        R = {(x,y):factor*(G[x]*kG[y]+G[y]*kG[x])*int(x!=y)
             for x, y in product(X,repeat=2)}
        disp = {w:sum(R[x,sub(x,w)] for x in X) for w in X}
        check(all(disp[w]==2*factor*deriv[w] for w in X), "displacement")
        check(sum(R.values())==2*s*s*a, "response total")
        weight = {x:a if x in E else F(1) for x in X[1:]}
        T = {h:dict(P[h]) for h in E}
        Y = [x for x in X[1:] if x not in E]
        resid = {w:1-a*sum(P[h][w] for h in E) for w in Y}
        for w in Y:
            T[w] = {h:a*P[h][w] for h in E}
            T[w].update({z:resid[w]*resid[z]/(2*len(X)) for z in Y if z!=w})
            T[w][w]=1-sum(T[w].values())
        check(all(sum(q.values())==1 and min(q.values())>=0 for q in T.values()), "completion")
        check(all(weight[w]*T[w][z]==weight[z]*T[z][w]
                  for w,z in product(T,repeat=2)), "balance")
        for h in E:
            check(sum(T[w][h] for w in T)==a+(1-a)*sum(T[h][w] for w in E), "returns")
        if factor == F(31,41)**3:
            g = G[E[0]]
            check(factor*(1+g*g)!=1-g*g and factor*(1+g*g)<(1-g)**2,
                  "detect nonspin contact")
    print("synthetic array entries", len(R), "balance tests", 2*len(T)**2)


if __name__ == "__main__":
    contact(6, [(i,(i+1)%6, 2) for i in range(6)])
    contact(8, [(i,i^h,w) for i in range(8) for h,w in ((1,2),(2,3),(4,5)) if i < (i^h)])
    arrays()
