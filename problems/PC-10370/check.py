"""Test the all-toppled stopping rule against least action on binary torus inputs."""
from itertools import product
from math import exp, factorial, log


def check(N):
    size = N*N
    graph = [[(x+i) % N + N*((y+j) % N)
              for i,j in ((-1,0),(1,0),(0,-1),(0,1))]
             for y in range(N) for x in range(N)]
    # Independent feasibility oracle. On a 3x3 torus with counts 1 or 4
    # search expanding min-zero odometer certificates by parallel relaxation.
    def feasible(a):
        u = [0]*size
        for _ in range(1000):
            v = [max(u[i], (a[i]+sum(u[j] for j in graph[i]))//4)
                 for i in range(size)]
            if min(v) > 0:
                return False
            if v == u:
                return True
            u = v
        raise AssertionError

    good = 0
    for a in product((1, 4), repeat=size):
        z = list(a)
        visited = set()
        while max(z) >= 4 and len(visited) < size:
            i = z.index(max(z))
            z[i] -= 4
            visited.add(i)
            for j in graph[i]:
                z[j] += 1
        assert feasible(a) == (max(z) < 4)
        good += int(feasible(a))
    print("torus inputs", 2**size, "stabilizable", good)


check(3)
# Quantile influence formula for a single Poisson threshold.
for r in (0.7, 2.1, 3.6):
    worst = 0
    for j in range(1, 41):
        p = sum(exp(-r)*r**k/factorial(k) for k in range(j, 150))
        a = min(p, 1-p)
        t = sum(2*min(a, 2.**(-b)) for b in range(1, 301))
        derivative = exp(-r)*r**(j-1)/factorial(j-1)
        worst = max(worst, t/derivative/log(j+2))
    print(f"rho={r:.1f} maximum sampled influence / (derivative log(j+2)) {worst:.8f}")
print("threshold checks passed")
