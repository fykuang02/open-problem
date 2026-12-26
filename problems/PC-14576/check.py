"""Momentum-resolved finite-cylinder probes. One thread, fixed Lanczos starts."""
import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
from collections import Counter
from itertools import combinations_with_replacement
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh


def run(L, W, cap):
    sites = L*W
    N = L*(W-1)//6
    assert 6*N == L*(W-1) and N % 2 == 0
    orbits = []
    index = {}
    for state in combinations_with_replacement(range(sites), N):
        if state in index or max(Counter(state).values()) > cap:
            continue
        o = []
        s = state
        while s not in index:
            index[s] = len(orbits), len(o)
            o.append(s)
            s = tuple(sorted((x+W) % sites for x in s))
        orbits.append(o)
    periods = np.array(list(map(len, orbits)))
    edges = []
    phi = np.pi/3*(np.arange(W)-(W-1)*.5)
    for x in range(sites):
        e = [((x+W) % sites, -np.exp(1j*phi[x % W])),
             ((x-W) % sites, -np.exp(-1j*phi[x % W]))]
        if x % W > 0:
            e.append((x-1, -1))
        if x % W < W-1:
            e.append((x+1, -1))
        edges.append(e)
    hops, costs = [], []
    for i, o in enumerate(orbits):
        c = Counter(o[0])
        costs.append(sum(a*(a-1)//2 for a in c.values()))
        for x, a in c.items():
            rem = list(o[0])
            rem.remove(x)
            for y, amp in edges[x]:
                if c[y] >= cap:
                    continue
                j, shift = index[tuple(sorted([*rem, y]))]
                v = amp*np.sqrt(a*(1+c[y])*len(o)/periods[j])
                hops.append((j, i, shift, v))
    row, col, shift = np.array([h[:3] for h in hops]).T
    vals = np.array([h[3] for h in hops])
    costs = np.array(costs, float)
    spectra = {1: [], 8: []}
    rng = np.random.default_rng(14576)
    print("L W cap N dim", L, W, cap, N, len(index), flush=True)
    # Antiunitary leg-reflection times conjugation sends q to -q.
    for k in range(L//2+1):
        q = k*2*np.pi/L
        keep = np.flatnonzero((periods*k) % L == 0)
        size = len(periods)
        h = coo_matrix((vals*np.exp(-1j*q*shift), (row, col)),
                       shape=(size, size)).tocsr()[keep][:, keep]
        assert abs(h-h.getH()).max() < 1.e-12
        for g in spectra:
            H = h + g*diags(costs[keep])
            start = rng.normal(size=len(keep))+1j*rng.normal(size=len(keep))
            e, vec = eigsh(H, k=1, which="SA", tol=1.e-11, v0=start)
            v = vec[:, 0]
            assert np.linalg.norm(H@v-e[0]*v) < 1.e-8
            if N == 2:
                assert abs(e[0]-np.linalg.eigvalsh(H.toarray())[0]) < 1.e-10
            z = np.zeros(size, complex)
            z[keep] = v/np.sqrt(periods[keep])
            spectra[g].append((e[0], z))

    for g, pairs in spectra.items():
        es = np.array([pairs[min(k, L-k)][0] for k in range(L)])
        k0 = np.argmin(es)
        q = k0*2*np.pi/L
        z = pairs[k0][1]
        print("U=%d ground k=%d E=%.7f half_gap=%.6f full_gap=%.6f"
              % (g, k0, es[k0], es[(k0+N//2) % L]-es[k0], es[(k0+N) % L]-es[k0]))
        print("sector minima above E", " ".join("%.5f" % x for x in es[:L//2+1]-es[k0]))
        # Annihilated column vectors v_x = b_x^m |psi>; Gram matrices give coherence.
        for charge in (1, 2):
            rem_id = {}
            rows, cols, data, upper = [], [], [], []
            assert k0 == 0
            kf = N//2
            qf = kf*2*np.pi/L
            ef, zf = pairs[kf]
            for s, (i, r) in index.items():
                a = z[i]*np.exp(1j*q*r)
                for x, n in Counter(s).items():
                    if n < charge:
                        continue
                    rem = list(s)
                    for _ in range(charge):
                        rem.remove(x)
                    j = rem_id.setdefault(tuple(rem), len(rem_id))
                    rows.append(j)
                    cols.append(x)
                    factor = np.sqrt(n if charge == 1 else n*(n-1))
                    data.append(a*factor)
                    if charge == 1:
                        upper.append(zf[i]*np.exp(1j*qf*r)*factor)
            V = coo_matrix((data, (rows, cols)), shape=(len(rem_id), sites)).tocsr()
            C = (V.getH()@V).toarray()
            if charge == 1:
                assert abs(C.trace()-N) < 1.e-10
                phase = np.exp(1j*phi)
                current = -2*np.imag(phase*np.diag(C[W:2*W, :W]))
                print("leg currents", " ".join("%.6f" % (0 if abs(j)<1.e-10 else j) for j in current))
                F = coo_matrix((upper, (rows, cols)), shape=V.shape).tocsr()
                A = (F.getH()@V).toarray()*np.sqrt(L)
                dens = np.diag(A)[:W]
                jx = 1j*(phase*np.diag(A[W:2*W, :W])-phase.conj()*np.diag(A[:W, W:2*W]))
                jy = np.zeros(W+1, complex)
                jy[1:-1] = 1j*(np.diag(A, -1)-np.diag(A, 1))[:W-1]
                rhs = (np.exp(1j*qf)-1)*jx+jy[:-1]-jy[1:]
                assert np.linalg.norm(rhs-1j*(ef-es[0])*dens)<1.e-8
                print("half mode density residues", " ".join("%.7f" % x for x in abs(dens)**2))
                print("half mode interleg current residues", " ".join("%.7f" % x for x in abs(jy[1:-1])**2))
            block = C[:W, sites//2:sites//2+W]
            print("charge %d trace/L %.7f antipodal %.6f" %
                  (charge, C.trace().real/L, np.linalg.norm(block)/(C.trace().real/L)))


for args in [(6, 3, 2), (12, 3, 2), (4, 4, 2), (8, 4, 2), (8, 4, 4)]:
    run(*args)
