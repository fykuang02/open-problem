"""Finite-root diagnostics for the asymptotic proof, Python + NumPy."""
import numpy as np


def solve(n, m):
    length = n*m
    v = 2*np.pi/n
    size = [m*(n-l) for l in range(1, n)]
    offset = np.cumsum([0]+size)
    slots = [slice(a, b) for a, b in zip(offset[:-1], offset[1:])]
    starts = []
    for l, count in enumerate(size, 1):
        a = np.pi*l/n
        # Midpoints of the continuum distribution.
        w = (np.arange(count)+0.5)*np.pi/length
        starts.append(np.log(np.sin(w)/np.sin(a+w))/v)
    x = np.concatenate(starts)

    for _ in range(15):
        jac = np.zeros((len(x), len(x)))
        y = np.zeros_like(x)
        for i, sub in enumerate(slots):
            u = x[sub]
            y[sub] = -np.pi*(np.arange(len(u))-(len(u)-1)/2)
            if i == 0:
                y[sub] += length*np.arctan(2*u)
                diag = length*2/(1+4*u*u)
            else:
                diag = np.zeros_like(u)
            for j, other in enumerate(slots):
                if abs(i-j)>1:
                    continue
                c, a = (-1, 1) if i == j else (1, 2)
                z = a*(u[:, None]-x[other][None, :])
                y[sub] += c*np.arctan(z).sum(axis=1)
                jac[sub, other] = -c*a/(1+z*z)
                diag -= jac[sub, other].sum(axis=1)
            jac[sub, sub] += np.diag(diag)
        if np.max(np.abs(y)) < 2e-11:
            break
        x -= np.linalg.solve(jac, y)
    assert np.max(np.abs(y)) < 2e-11
    return [np.zeros(length)]+[x[t] for t in slots]+[np.array([])]


def diagnostics(n, m):
    length = n*m
    levels = solve(n, m)
    v = 2*np.pi/n
    radius = np.log(length)/v
    base = (2*np.eye(n-1)-np.eye(n-1, k=1)-np.eye(n-1, k=-1))
    qmom = np.array([np.dot(u, u) for u in levels[1:-1]])
    expected = np.array([len(u)/4 for u in levels[1:-1]]) - base@qmom/2
    residues = []
    for i in range(1, n):
        u = levels[i]
        adj = np.concatenate([levels[i-1], levels[i+1]])
        assert np.all(np.diff(u) > 0)
        d = u[:, None]-u[None, :] + np.eye(len(u))
        log_num = np.log(np.abs(u[:, None]-adj[None, :]+0.5j)).sum(axis=1)
        log_den = np.log(np.abs(d*(d+1j))).sum(axis=1)-np.log(2)/2
        mass = np.exp(log_num-log_den)
        residues.append(mass.sum())
        assert abs(mass.sum()-expected[i-1]) < 1e-9
        for x in (-radius, 0.113, 0.4+0.04j, 2*radius+0.5j):
            direct = np.exp(np.log((x-adj).astype(complex)).sum()
                            -np.log(((x-u)**2+0.25).astype(complex)).sum())
            fraction = 1 - np.sum(mass/((x-u)**2+0.25))
            assert abs(direct-fraction) < 2e-10
    # The exact bulk values in the question at N=2,3,4.
    bulk = {2:1-2*np.log(2), 3:1-np.log(3)-np.pi/(3*np.sqrt(3)),
            4:1-1.5*np.log(2)-np.pi/4}[n]
    e = 1-np.sum(1/(0.25+levels[1]**2))/length
    remainder = length**2*(e-bulk)+np.pi*v*(n-1)/6
    assert remainder < 0
    cartan_sum = np.linalg.inv(base).sum()
    assert abs(cartan_sum-n*(n**2-1)/12) < 1e-10
    coefficient = v**4/(8*np.pi**2)*cartan_sum
    assert abs(coefficient-np.pi**2*(n*n-1)/(6*n**3)) < 1e-10
    ratio = -remainder*np.log(length)**3/coefficient
    print(n, length, "residue total minus first two terms",
          *[f"{z-radius/np.pi-np.log(radius)/(2*np.pi**2):.5f}" for z in residues],
          "scaled energy remainder", f"{ratio:.5f}")


for colors in (2, 3, 4):
    for copies in (16, 48, 96):
        diagnostics(colors, copies)
