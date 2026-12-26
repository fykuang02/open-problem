import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

# 3D cubic array, upper slab boundary z=0, top sphere centers z=r.
# Straight continuation begins at a Haar point on the boundary.
rng = np.random.default_rng(91277)
r = .31
w = 1-2*r
N = 3000
offsets = np.array([[x, y] for x in (-1, 0, 1) for y in (-1, 0, 1)])
for t in (1000., 8000., 64000.):
    # Hemisphere coordinate is uniform in d=3 before conditioning.
    a = (w/t)*(1-np.sqrt(rng.random(N)))
    phi = rng.uniform(0, 2*np.pi, N)
    v = np.column_stack((np.cos(phi), np.sin(phi)))*np.sqrt(1-a*a)[:, None]
    x = rng.random((N, 2))
    ids = np.arange(N)
    depth = np.full(N, np.nan)
    normal = np.full(N, np.nan)
    # Unit segments, enumerate nearest sphere centers to segment midpoint.
    for step in range(int(20*t**(1/3))):
        if not len(ids):
            break
        assert (step+1)*a[ids].max() < 2*r
        xy = x[ids] + step*v[ids]
        centers = np.round(xy+.5*v[ids])[:, None, :] + offsets[None, :, :]
        rel = centers - xy[:, None, :]
        z = r-step*a[ids, None]
        dot = np.sum(rel*v[ids, None, :], axis=2)+z*a[ids, None]
        disc = dot**2-np.sum(rel**2, axis=2)-z**2+r*r
        root = dot-np.sqrt(np.maximum(0., disc))
        root[(disc <= 0) | (root < 0) | (root > 1)] = np.inf
        arg = np.argmin(root, axis=1)
        ok = np.isfinite(root.min(axis=1))
        rows = np.flatnonzero(ok)
        hit = ids[ok]
        depth[hit] = (step+root[rows, arg[ok]])*a[hit]
        cosine = np.sqrt(disc[rows, arg[ok]])/r
        normal[hit] = 2*cosine*(1-depth[hit]/r)-a[hit]
        ids = ids[~ok]
    assert len(ids) < .1*N
    print("t=%5d hit=%d/%d scaled median depth=%.4f outward speed=%.4f" %
          (t, N-len(ids), N, np.nanmedian(depth)*t**(2/3),
           np.nanmedian(normal)*t**(1/3)))
    assert .05 < np.nanmedian(normal)*t**(1/3) < 5
