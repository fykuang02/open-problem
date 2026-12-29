"""Exact dyadic calculus for tangent.md on a convex polynomial.
The manufactured graph and potential are separate from the Ising model.
"""
from fractions import Fraction as Q
from itertools import product


def require(condition):
    if not condition:
        raise ArithmeticError("dyadic identity failed")


def averaged(power, x, height, d, a, b):
    # Integrate (ax+b(height-y))**power in y from d/2 to 3d.
    hi = a*x + b*(height-d/2)
    lo = a*x + b*(height-3*d)
    return (hi**(power+1) - lo**(power+1)) / (b*(power+1))


def test():
    # The potential is a sum of c*(ax+bt)**4/4, with integer c.
    potential = ((1, 1, 1), (2, -3, 1), (3, 1, -2))
    K = 8
    N = 2**K
    r = [Q((-1)**i, 4) + Q((i*i + 3*i + 8) % 17 - 8, 24) for i in range(N)]
    height = [Q(0)]
    for z in r:
        height.append(height[-1] + z/N)
    def project(row, j):
        n = N // (2**j)
        return [z for i in range(0, N, n) for z in [sum(row[i:i+n])/n]*n]
    def difference(row, j):
        low = project(row, j-1) if j else [0]*N
        return [a-b for a, b in zip(project(row, j), low)]
    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))/N
    deltas = [difference(r, j) for j in range(K+1)]
    require(sum(dot(v, v) for v in deltas) == dot(r, r))
    bad = count = 0
    for k in range(K+1):
        m = N//(2**k)
        d = Q(16, 2**k)
        u = project(r, k)
        def gradient(i):
            x = Q(i, N)
            return tuple(sum(c*z*averaged(3, x, height[i], d, a, b)
                             for c, a, b in potential
                             for z in [(a, b)[l]]) for l in range(2))
        H = [gradient(i) for i in range(0, N+1, m)]
        A = []
        for i in range(2**k):
            row = tuple((p-q)*(2**k) for p, q in zip(H[i+1], H[i]))
            i0, slope = i*m, u[i*m]
            require(slope == (height[i0+m]-height[i0])*(2**k))
            def form(x):
                y = height[i0] + slope * (x-Q(i0, N))
                return sum(3*c*(a+b*slope)**2*averaged(2, x, y, d, a, b)
                           for c, a, b in potential)
            # Simpson is exact here, since the Hessian is quadratic.
            l, right = Q(i0, N), Q(i0+m, N)
            exact = (form(l) + 4*form((l+right)/2) + form(right)) / 6
            require(exact == row[0] + slope*row[1] and exact > 0)
            bad += exact != row[0] - slope*row[1]
            A += [row] * m
            count += 1
        x, y = map(list, zip(*A))
        total = sum(x)/N + dot(u, y)
        require(total > 0)
        for w in range(1, k+2):
            j0 = k-w
            coarse = dot(u, project(y, j0)) if j0 >= 0 else 0
            if j0 >= 0:
                coarse += sum(x)/N
            window = sum(dot(deltas[j], difference(y, j)) for j in range(j0+1, k+1))
            if j0 < 0:
                window += sum(x)/N
            require(total == coarse + window)
    require(bad > count//2)
    print("dyadic cells", count, "reversed-slope rejections", bad)
    print("projection windows", (K+1)*(K+2)//2)


def matrix_test():
    # Directly check the decomposition used for the rank-one defect.
    count = 0
    for a, b, z1, z2, z3 in product(range(-2, 3), repeat=5):
        n = (-a, -b, 1+a+b)
        z = (z1, z2, z3)
        normal = sum(u*v for u, v in zip(n, z))
        for j in range(3):
            require(z[j] == normal + (z1-z3)*(a+(j == 0)) + (z2-z3)*(b+(j == 1)))
        count += 1
    print("normal decompositions", count)


if __name__ == "__main__":
    test()
    matrix_test()
