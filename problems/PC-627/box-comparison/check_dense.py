"""Finite checks for dense.md, using the Python standard library."""
from fractions import Fraction
from itertools import combinations, product
from math import factorial, prod


def require(ok):
    if not ok:
        raise ArithmeticError("finite check failed")


def spin_checks():
    # 2 x 2 x 3 periodic graph, with one oriented bond per site and
    # direction, including both parallel bonds along the short axes.
    shape = (2, 2, 3)
    sites = list(product(*(range(d) for d in shape)))
    n = len(sites)
    def shift(x, i, sign=1):
        z = list(x)
        z[i] = (z[i] + sign) % shape[i]
        return sites.index(tuple(z))
    def block(u, v):
        return sum(1 << j for j, x in enumerate(sites)
                   if all(a <= b <= c for a, b, c in zip(u, x, v)))
    boxes = [m for u in sites for v in sites if (m := block(u, v))]
    edges = [(j, shift(x, i), w) for j, x in enumerate(sites)
             for i, w in enumerate((2, 3, 5))]
    root = (shift(sites[0], 2), shift(sites[0], 2, -1))
    # Use twice the symmetrized axis-3 energy. All nonzero global
    # factors cancel from the tests below.
    spin = [[0]*n for _ in range(n)]
    mix = [[0]*n for _ in range(n)]
    z = energy = 0
    for s in product((-1, 1), repeat=n):
        w = prod(a for u, v, a in edges if s[u] == s[v])
        e = s[0] * sum(s[i] for i in root)
        z += w
        energy += w * e
        for i in range(n):
            for j in range(n):
                spin[i][j] += w*s[i]*s[j]
                mix[i][j] += w*e*s[i]*s[j]
    # Unnormalized p and Q, respectively.
    p = spin[0]
    q = [[z*mix[i][j] - energy*spin[i][j] for j in range(n)]
         for i in range(n)]
    require(min(p)>0 and all(q[i][i] == 0 and min(q[i])>=0
                            for i in range(n)))
    size = sum(map(sum, q))
    require(size>0)
    aux = [2*sum(q[i])*sum(p) - p[i]*size for i in range(n)]
    require(min(aux)>=0 and sum(aux) == sum(p)*size)
    for i,x in enumerate(sites):
        y = tuple(-b % a for a,b in zip(shape, x))
        require(aux[i] == aux[sites.index(y)])
    def mask_sum(values):
        arr = [0]
        for a in values:
            arr += [v+a for v in arr]
        return arr
    def indexes(mask):
        return [i for i in range(n) if mask & (1 << i)]
    pm = mask_sum(p)
    qm = [mask_sum(row) for row in q]
    for h in range(1,1 << n):
        square = sum(qm[i][h] for i in indexes(h))
        for x in range(n):
            require(p[x]*square <= 2*pm[h]*qm[x][h])
    for a,b in product(boxes, repeat=2):
        cross = sum(qm[i][b] for i in indexes(a))
        for x in range(n):
            require(p[x]*cross <= 2*(pm[b]*qm[x][a]+pm[a]*qm[x][b]))
    print("12-site spin enumeration, conditional variance and triangle",
          n*((1 << n)-1), n*len(boxes)**2)


def interpolation():
    tests = 0
    for n in (9, 12, 16):
        for k in range(1, 6):
            for m in range(2*(k+1), n+1):
                # The extremal lower spacings are enough to bound
                # the absolute Lagrange denominator for every subset.
                step = m//(k+1)
                require(4*k*step >= m)
                require(k**k <= 3**k * factorial(k))
                for subset in combinations(range(n), m):
                    nodes = subset[:(k+1)*step:step]
                    require(len(nodes) == k+1)
                    for j,a in enumerate(nodes):
                        denom = prod(abs(a-b) for b in nodes if b != a)
                        require(denom >= step**k*factorial(j)*factorial(k-j))
                    tests += 1
                # Full basis recovery at the extremal left and right
                # choices. The bound is checked without floating point.
                for start in (0,n-m):
                    nodes = [start+step*j for j in range(k+1)]
                    for x in range(n):
                        basis = [prod(Fraction(x-b,a-b)
                                      for b in nodes if b != a) for a in nodes]
                        require(sum(map(abs,basis)) <= Fraction(24*n,m)**k)
                        for power in range(k+1):
                            require(sum(w*y**power for w,y in zip(basis,nodes))
                                    == x**power)
    print("integer interpolation subsets", tests)


def geometry():
    count = 0
    for h in (32, 64, 128):
        def cell(u):
            a = abs(u)
            step = (1 << (a.bit_length()-1))//h
            require(step > 0)
            left = a // step * step
            return (left,left+step-1) if u>0 else (-left-step+1,-left)
        for length in range(2*h,2049):
            u = cell(25*length//2)
            v = cell(-(3*length//2))
            require(12*length <= u[0] <= u[1] <= 13*length)
            require(-2*length <= v[0] <= v[1] <= -length)
            for spin in (12*length,13*length):
                for x in cell(spin):
                    for partner in (5*length-1,28*length+1,-length):
                        for y in cell(partner):
                            require(4*abs(x-y) >= max(abs(x),abs(y)))
                            count += 1
    print("dyadic endpoint gaps", count)


if __name__ == "__main__":
    spin_checks()
    interpolation()
    geometry()
