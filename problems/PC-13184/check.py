"""Finite exact SOS extraction and a one-excursion coefficient check."""
from itertools import product
from fractions import Fraction
import numpy as np
from threadpoolctl import threadpool_limits

threadpool_limits(limits=1)
wind, n = 2, 3
paths = [(0, i, j) for i, j in product(range(-1, 2), repeat=2)]
steps = range(-2, 3)
# Direct sum over rooted base heights, keeping |d|<=2, |w|<=1.
total = moment = 0
for a, b in product(range(-2, 3), range(-4, 5)):
    if abs(a-b) > 2 or abs(b+wind) > 2:
        continue
    for w in product(paths, repeat=n):
        h = [[base+v for v in col] for base, col in zip((0, a, b), w)]
        h.append([v-wind for v in h[0]])
        energy = sum(abs(h[i+1][j]-h[i][j])+abs(h[i][j]-h[i][(j+1)%n])
                     for i, j in product(range(n), repeat=2))
        weight = 2**(72-energy)
        total += weight
        moment += a*a*weight
# At z=1/2 assign a factor 2^22 per column to the residual weight.
matrices = {}
for d in steps:
    arr = np.empty((len(paths), len(paths)), dtype=object)
    for i, w in enumerate(paths):
        tv = sum(abs(x-y) for x, y in zip(w, w[1:]+w[:1]))
        for j, v in enumerate(paths):
            penalty = sum(max(y-x-d, 0) for x, y in zip(w, v))
            arr[i, j] = 2**(22-tv-2*penalty)
    matrices[d] = arr
trace = square = 0
for d, e in product(steps, repeat=2):
    f = wind-d-e
    if f in steps:
        value = np.trace(matrices[d]@matrices[e]@matrices[f])
        trace += value
        square += d*d*value
assert (total, moment) == (trace, square)
print("restricted 3x3 exact integral partition and second moment matched")
print("root-neighbor variance", Fraction(square, trace)-Fraction(wind, n)**2)

# Restriction to zero and one excursion agrees through order lambda^2.
# Place both jumps uniformly on distinct sites of a short mesh.
paths = [np.zeros(5)]
for a, b in product(range(4), repeat=2):
    if a != b:
        path = np.zeros(5)
        path[a+1:] += 1
        path[b+1:] -= 1
        paths.append(path)
M = np.array([[max(v-w) for v in paths] for w in paths])


def derivatives(s, lam):
    probs = np.array([1]+[lam**2/(len(paths)-1)]*(len(paths)-1))/(1+lam**2)
    U = s**M*probs
    eigenvalues, vectors = np.linalg.eig(U)
    i = np.argmax(eigenvalues.real)
    r = eigenvalues[i].real
    v = vectors[:, i].real
    left_vals, left_vecs = np.linalg.eig(U.T)
    u = left_vecs[:, np.argmax(left_vals.real)].real
    u /= u@v
    dr = u@(M*U)@v
    dv = np.linalg.solve(r*np.eye(len(v))-U+np.outer(v, u), (M*U)@v-dr*v)
    ddr = u@(M*M*U)@v+2*u@(M*U)@dv
    return s/(1-s)+dr/r, s/(1-s)**2+ddr/r-(dr/r)**2


for theta in (0.5, 1., 2.):
    pred = -2*theta**2/(1+theta)
    est = []
    for lam in (.08, .04, .02):
        s = theta/(1+theta)
        for _ in range(5):
            slope, var = derivatives(s, lam)
            s *= np.exp((theta-slope)/var)
        assert abs(slope-theta) < 1e-11
        est.append((var-theta*(1+theta))/lam**2)
    assert abs(est[-1]-pred) < .002
    print(f"theta={theta:g} prediction={pred:.6f} coefficients",
          *(f"{x:.6f}" for x in est))
