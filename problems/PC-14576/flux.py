"""Momentum-resolved finite-cylinder probes. One thread, fixed Lanczos starts."""
import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
from collections import Counter
from itertools import combinations_with_replacement
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh


def run(L, W, cap, theta):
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
    phi = np.pi/3*(np.arange(W)-(W-1)*.5)+theta/L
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
    for k in range(L):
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


    res=[]
    for g,record in spectra.items():
        E=np.array([item[0] for item in record])
        k0=E.argmin()
        gaps=E[(k0+np.array([N//2,-N//2]))%L]-E[k0]
        print("theta/pi %.4f U %d ground %d plus %.7f minus %.7f min %.7f"%(theta/np.pi,g,k0,*gaps,gaps.min()),flush=True)
        res.append(gaps.min())
    return res

data=np.array([run(8,4,2,2*np.pi*i/16) for i in range(16)])
assert np.allclose(data[1:],data[:0:-1],atol=1e-8)
print("flux means",data.mean(axis=0),"number softer at U=8",np.sum(data[:,1]<data[:,0]))
