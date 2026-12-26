from itertools import product
from math import log, cos, pi, sqrt, exp
from cmath import exp as cexp
from collections import Counter

q, L = 3, 4
V = L**2
colors = set(range(q))
rows = [row for row in product(range(q), repeat=L) if all(row[i] != row[i-1] for i in range(L))]
nextrow = {row: [r for r in rows if all(a != b for a, b in zip(row, r))] for row in rows}
spins = [1., complex(-.5, sqrt(3)/2), complex(-.5, -sqrt(3)/2)]


def adj(i):
    x, y = i % L, i//L
    return [y*L+(x+j) % L for j in (-1, 1)]+[(i+j*L) % V for j in (-1, 1)]


nb = [adj(i) for i in range(V)]
M, W, X = [[0.]*V for _ in range(3)]
frequencies = [[cexp(2j*pi*((k % L)*(i % L)+(k//L)*(i//L))/L) for i in range(V)]
               for k in range(V)]
c = [(cos(2*pi*(i % L)/L)+cos(2*pi*(i//L)/L))/2 for i in range(V)]
count = bad = 0
dist = Counter()
cov = [0j]*V
step1 = step2 = 0.
for a in rows:
    for b in nextrow[a]:
        for g in nextrow[b]:
            for h in nextrow[g]:
                if a not in nextrow[h]:
                    continue
                s = a+b+g+h
                count += 1
                A = [{s[j] for j in nbr[:2]} for nbr in nb]
                dist[tuple(sorted(A[0]))] += 1
                bad += A[0] != colors-A[L]
                B = [colors-{s[j] for j in nbr} for nbr in nb]
                m = [sum(spins[r] for r in pal)/len(pal) for pal in B]
                x = [spins[r] for r in s]
                v = [z-y for z, y in zip(x, m)]
                for i in range(V):
                    cov[i] += v[0]*v[i].conjugate()
                step1 += sum(abs(m[0]-m[j])**2 for j in nb[0])/8
                step2 += sum(abs(m[0]-m[k])**2 for j in nb[0] for k in nb[j])/32
                for spec, arr in ((M, m), (W, v), (X, x)):
                    for k, phase in enumerate(frequencies):
                        # Complex 3-color embedding, two real vector coordinates.
                        spec[k] += sum(abs(sum(z*f(u) for z, u in zip(phase, arr)))**2
                                       for f in (lambda t: t.real, lambda t: t.imag))/V**2
for spec in M, W, X:
    for i in range(V):
        spec[i] /= count
assert abs(sum(X)-1) < 1.e-10
assert abs(sum(M)+sum(W)-1) < 1.e-10
gap1 = sum((1-t)*v for t, v in zip(c, M))
gap2 = sum((1-t*t)*v for t, v in zip(c, M))
assert abs(gap1-step1/count) < 1.e-10 and abs(gap2-step2/count) < 1.e-10
far = max(abs(cov[i])/count for i in range(1, V) if i not in nb[0])
assert far < 1.e-10
entropy = sum(t/count*log(count/t) for t in dist.values())
delta = bad/count
assert 2*delta/(2*q*q) <= entropy
assert 2*log(count)/V <= log(2)-delta/(2*q*q)+entropy/2
print('4x4 proper colorings', count, 'bad fraction', round(delta, 8))
print('palette entropy', round(entropy, 8), 'max residual covariance beyond neighbors', round(far, 10))
print('walk forms', round(gap1, 8), round(gap2, 8), 'spin staggered fraction', round(X[10], 8))
for d in (10000, 20000, 40000):
    D = 2*(d-1)
    side = 2*int(exp(d/(128*q*q))/2)
    bound = exp(1+q*log(2)-D/(64*q*q))+8*q**3*(1+D)**3/D*exp(-(d-1)*log(4))
    loss = (6+1.5*d*side**2)*bound
    assert 0 < loss < 1
    print('d', d, 'side', side, 'palette spectral loss bound', format(loss, '.4g'))
