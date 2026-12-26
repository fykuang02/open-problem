"""Check the spin projection in the site basis on a 3 by 3 torus."""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
from itertools import combinations, product
from math import comb
import numpy as np

L = 3
sites = list(product(range(L), repeat=2))
eps = lambda k: -2*sum(np.cos(2*np.pi*i/L) for i in k)
shift = lambda k, a: ((k[0]+1) % L, (k[1]+a) % L)
plane = np.exp(2j*np.pi*np.array(sites)@np.array(sites).T/L)/L
unit = {(1, 0), (0, 1), (2, 0), (0, 2)}
neighbors = [[j for j, y in enumerate(sites) if tuple((a-b) % L for a, b in zip(x, y)) in unit]
             for x in sites]


def test(F, p):
    n = len(F)
    s = n/2-p
    f = [sites.index(k) for k in F]
    q = sites.index((1, 1))
    weights = []
    kinetic = []
    signatures = set()
    for up_to_down in combinations(F, p):
        up = set(F)-set(up_to_down)
        down = {shift(k, 1) for k in up_to_down}
        sig = tuple(sorted([*up, *down]))
        assert sig not in signatures
        signatures.add(sig)
        d = len(up & down)
        weights.append((n-2*p+1)/(n-p-d+1))
        kinetic.append(sum(eps(k) for k in sig))
    formula = np.average(kinetic, weights=weights)
    # Constrained basis ordered by site. The lowering and raising signs are +1.
    states, psi = [], []
    for pos in combinations(range(L*L), n):
        amp = np.linalg.det(plane[np.ix_(pos, f)])
        for down in combinations(pos, p):
            states.append((pos, frozenset(down)))
            psi.append(amp*np.prod([L*plane[x, q] for x in down])/np.sqrt(comb(n, p)))
    psi = np.array(psi)
    assert abs(np.vdot(psi, psi)-1) < 1.e-11
    ix = {u: i for i, u in enumerate(states)}

    def smsp(z):
        res = np.zeros_like(z)
        for i, (occ, ds) in enumerate(states):
            for x in ds:
                sub = ds-{x}
                for y in occ:
                    if y not in sub:
                        res[ix[occ, sub | {y}]] += z[i]
        return res

    # The target S=M is the zero eigenspace of S^- S^+.
    for j in range(1, p+1):
        psi -= smsp(psi)/(j*(2*s+j+1))
    assert np.linalg.norm(smsp(psi)) < 1.e-11
    mass = np.vdot(psi, psi).real
    assert abs(mass-np.mean(weights)) < 1.e-11
    hpsi = np.zeros_like(psi)
    for i, (occ, ds) in enumerate(states):
        for x in occ:
            for y in neighbors[x]:
                if y in occ:
                    continue
                new = tuple(sorted((set(occ)-{x}) | {y}))
                dnew = (ds-{x}) | {y} if x in ds else ds
                sign = (-1)**sum(min(x, y) < j < max(x, y) for j in occ)
                hpsi[ix[new, dnew]] -= sign*psi[i]
    energy = np.vdot(psi, hpsi)/mass
    assert abs(energy-formula) < 1.e-10
    print(n, f"{s:.1f}", len(states), f"{mass:.8f} {energy.real:.8f} {formula:.8f}")


print("N S site-dimension weight site-energy formula-energy")
for count in (4, 5):
    sea = [(0, 0), (1, 0), (2, 0), (0, 1), (0, 2)][:count]
    for p in range(count//2+1):
        test(sea, p)
    complete = [sum(all(((k[0]+j) % L, (k[1]+a*j) % L) in sea for j in range(L))
                    for k in sites)//L for a in (0, 1)]
    assert complete == [1, 0]
    print("full orbits for axial and diagonal twists", complete)
