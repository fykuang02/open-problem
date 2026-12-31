import cmath
import math

for L in (16, 32, 64):
    n = L*L
    x = 1.23
    q = cmath.exp(2j*x/L)
    d = [cmath.exp(0.13j*math.sin(0.17*j)) for j in range(n)]
    s = 0j
    increments = 0j
    worst = 0.
    for j, v in enumerate(d):
        s += q**j * v
        if j:
            increments += q**j * (d[j]-d[j-1])
        error = abs((1-q)*s - (d[0] + increments - q**(j+1)*v))
        worst = max(worst, error)
    assert worst < 1.e-10
    rows = [[2/L if j//(n//4) == i else 0 for j in range(n)] for i in range(4)]
    assert all(sum(a*b for a,b in zip(r,t)) == int(i==j)
               for i,r in enumerate(rows) for j,t in enumerate(rows))
    print(f"n={n} Abel residual < 1e-10 and four orthonormal block rows")
