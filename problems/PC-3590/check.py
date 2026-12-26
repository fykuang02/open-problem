"""Exact dyadic projection tests for the 36-site kagome torus."""
from itertools import product, combinations
from math import sqrt
import os
os.environ['NUMBA_NUM_THREADS'] = '1'
import numpy as np
from scipy.linalg import eigh
from numba import njit

# Triangular centers modulo (2,2), (-2,4).
def key(x, y):
    return (2*x+y) % 6, (y-x) % 6


coords = {}
for x, y in product(range(6), repeat=2):
    coords.setdefault(key(x, y), (x, y))
cells = list(coords.values())
index = {key(*v): i for i, v in enumerate(cells)}
dirs = [(1, 0), (0, 1), (-1, 1)]
ends = []
for x, y in cells:
    for a, b in dirs:
        ends.append(frozenset((index[key(x, y)], index[key(x+a, y+b)])))
lookup = {e: i for i, e in enumerate(ends)}
assert len(lookup) == 36
triangles = [t for t in combinations(range(36), 3)
             if len(set().union(*(ends[i] for i in t))) == 3]
bonds = np.array([e for t in triangles for e in combinations(t, 2)])
assert len(triangles) == 24 and len(bonds) == 72
adj = [set() for _ in ends]
for i, j in bonds.tolist():
    adj[i].add(j)
    adj[j].add(i)


def generate(p, remaining):
    if not remaining:
        yield bytes(p)
        return
    i = min(remaining, key=lambda x: len(adj[x] & remaining))
    for j in sorted(adj[i] & remaining):
        p[i], p[j] = j, i
        yield from generate(p, remaining-{i, j})


states = sorted(generate([0]*36, set(range(36))))
assert len(states) == 8192 == len(set(states))
pos = {p: i for i, p in enumerate(states)}
states = np.frombuffer(b''.join(states), dtype=np.uint8).reshape(-1, 36)
sign = np.where((states.astype(int)-np.arange(36)) % 3 == 1, 1, -1)
assert np.all(np.take_along_axis(sign, states, axis=1) == -sign)


def perm(x, y, r, mirror):
    if mirror:
        x, y = x+y, -y
    for _ in range(r):
        x, y = -y, x+y
    return x, y


labels = list(product(cells, range(6), range(2)))
action = []
for (dx, dy), r, m in labels:
    cells_map = [index[key(x+dx, y+dy)] for x, y in
                 [perm(u, v, r, m) for u, v in cells]]
    p = np.array([lookup[frozenset(cells_map[i] for i in e)] for e in ends],
                 dtype=np.uint8)
    image = p[states[:, np.argsort(p)]]
    action.append([pos[row.tobytes()] for row in image])
action = np.array(action)
inverse = action.argsort(axis=1)
reps, group, which = [], np.full(8192, -1), np.full(8192, -1)
for i in range(8192):
    if group[i] == -1:
        which[action[:, i]] = len(reps)
        group[action[:, i]] = np.arange(len(action))
        reps.append(i)
assert np.all(action[group, np.array(reps)[which]] == np.arange(8192))


@njit
def overlap(a, b, u, v, edges):
    parity = np.zeros(36, np.int64)
    g = 1
    for k in range(36):
        if parity[k]:
            continue
        g *= 2
        i = k
        while True:
            j = a[i]
            parity[i], parity[j] = k+1, -k-1
            g *= -u[i]*v[j]
            i = b[j]
            if i == k:
                break
    h = 0
    for i, j in edges:
        if parity[i] == parity[j]:
            h += 3
        elif parity[i] == -parity[j]:
            h -= 3
    return 8*g, 2*g*h


@njit
def moments(states, signs, edges, reps, faces):
    out = np.zeros((len(reps), len(states), 3), np.int64)
    for row, ia in enumerate(reps):
        a, u = states[ia], signs[ia]
        for ib in range(len(states)):
            g, x = overlap(a, states[ib], u, signs[ib], edges)
            out[row, ib, 0] = g
            out[row, ib, 1] = x
            out[row, ib, 2] = -18*x
        for tri in faces:
            if a[tri[0]] in tri or a[tri[1]] in tri:
                continue
            for d in range(3):
                i, j = tri[d], tri[(d+1) % 3]
                c, w = a.copy(), u.copy()
                c[i], c[j] = a[j], a[i]
                c[a[i]], c[a[j]] = j, i
                w[i], w[j] = u[j], u[i]
                for ib in range(len(states)):
                    _, x = overlap(c, states[ib], w, signs[ib], edges)
                    out[row, ib, 2] += x//2
        assert out[row, ia, 0] == 2**21 and out[row, ia, 1] == -27*2**20
    return out


raw = moments(states, sign, bonds, np.array(reps), np.array(triangles))
print('dimer states', len(states), 'space-group orbits', len(reps), flush=True)


def project(k, inversion, reflection):
    subgroup, phases = [], []
    for i, ((x, y), r, m) in enumerate(labels):
        if r == 0 or (inversion and r == 3):
            subgroup.append(i)
            phases.append((k[0]*x+k[1]*y+3*(inversion == -1 and r == 3)+
                           3*(reflection == -1 and m)) % 6)
    a = action[subgroup]
    phases = np.array(phases)
    ii = [i for i in range(8192) if a[:, i].min() == i and
          np.all(phases[a[:, i] == i] == 0)]
    rows = np.zeros((len(ii), len(ii), 2, 3), np.int64)
    z = np.array([(2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1)])
    for i, rep in enumerate(ii):
        for j in range(len(a)):
            col = inverse[group[rep], a[j, ii]]
            rows[i] += raw[which[rep], col, None, :]*z[phases[j], :, None]
    # Orbit vectors use the full subgroup with normalization 1/sqrt(|G|).
    # One sum then suffices, by covariance.
    assert np.array_equal(rows[:, :, 0], rows[:, :, 0].swapaxes(0, 1))
    assert np.array_equal(rows[:, :, 1], -rows[:, :, 1].swapaxes(0, 1))
    return rows


def test(rows, name):
    n = len(rows)
    mats = (rows[:, :, 0]+1j*sqrt(3)*rows[:, :, 1])/2**22
    g, x, y = mats.transpose(2, 0, 1)
    E = eigh(x, g, eigvals_only=True)
    f = x + 499*g/32
    ff = y + 499*x/16 + (499/32)**2*g
    d = eigh(3*f/8-9*ff/256, g, eigvals_only=True)[0]
    # B = 2a F - a^2 F^2 - tau I on the dimer columns. a=3/16.
    # Entries are (R+i sqrt(3) S)/2^40. Verify by an integer residual.
    tau = 5/64
    coeff = np.array([3*499*1024-9*499**2-5*2**12,
                      3*2**15-9*499*64, -9*1024], dtype=np.int64)
    assert 3*int(np.max(np.abs(rows)))*int(np.max(np.abs(coeff))) < 2**62
    u, v = (rows @ coeff).transpose(2, 0, 1)
    target = (u+1j*sqrt(3)*v)/2**40
    assert np.max(abs(target-(3*f/8-9*ff/256-tau*g))) < 1e-10
    shift = 2**-10
    low = np.linalg.cholesky(target-shift*np.eye(n))
    r = np.rint(low.real*2**20).astype(np.int64)
    s = np.rint(low.imag*2**20/sqrt(3)).astype(np.int64)
    m = int(max(abs(r).max(), abs(s).max()))
    assert 4*n*m*m < 2**61
    h = u - (r@r.T + 3*(s@s.T))
    l = v - (s@r.T - r@s.T)
    h[np.diag_indices(n)] -= 2**30
    assert 3*n*int(max(abs(h).max(), abs(l).max())) < 2**62
    residual = (abs(h)+2*abs(l)).sum(axis=1).max()
    assert residual < 2**30
    print(name, n, 'min', f'{E[0]:.7f}', 'deficit', f'{d:.6f}', 'exact residual',
          int(residual), 'below -15.0218318', sum(E < -15.0218318), flush=True)
    return E


results = []
for name, k, deg in [('G', (0, 0), 1), ('M', (0, 3), 3),
                     ('K', (4, 2), 2), ('Q', (2, 1), 6)]:
    for inversion, reflection in product([1, -1] if deg < 4 and deg != 2 else [0], [1, -1]):
        data = project(k, inversion, reflection)
        vals = test(data, (name, inversion, reflection))
        results.extend(list(vals)*deg)
assert len(results) == 8192
results.sort()
assert abs(results[0]+15.1858318) < 1e-7
assert results[67] < -15.021832 and results[68] > -15.021831
print('bracketing levels', format(results[67]-results[0], '.7f'),
      format(results[68]-results[0], '.7f'))
print('ground state per site', format(results[0]/36, '.8f'), 'count at gap .164',
      sum(e < results[0]+.164 for e in results), 'rank 183 gap', format(results[182]-results[0], '.7f'))
