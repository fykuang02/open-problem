"""Python 3.11+ with NumPy. Run python check.py in this directory."""
import numpy as np


def hartley(n):
    t = (2*np.pi/n)*np.outer(np.arange(n), np.arange(n))
    return (np.cos(t)+np.sin(t))/np.sqrt(n)


def pair_order(n):
    order = [0]
    for j in range(1, (n+1)//2):
        order.extend((j, n-j))
    if n % 2 == 0:
        order.append(n//2)
    assert sorted(order) == list(range(n))
    return order


def run(n):
    rng = np.random.default_rng(411+n)
    # One bin, one spare uniform coordinate. Exclude unused internal mode.
    N = n+1
    a = hartley(N)[:, 1:]
    h = hartley(n)
    order = pair_order(n)
    v = a @ (rng.choice([-1, 1], n)[:, None]*h[:, order])
    p = (np.arange(2*n)+0.5)/(2*n)
    x = 1 + np.tan((2*p-1)*np.arctan(2))/4
    # Use a complex test frequency away from the poles.
    z = 0.91+0.025j
    limit = None
    for compact in (True, False):
        f = np.zeros_like(v)
        f[:n] = np.eye(n) if compact else h
        u = np.block([[v, v], [f, -f]])/np.sqrt(2)
        assert np.linalg.norm(u.T@u-np.eye(2*n)) < 1e-10
        proj = np.vstack((a, np.zeros_like(a)))
        dyn = (u*x**2) @ u.T
        singular = np.linalg.svd(a.T @ dyn[:N, N:] @ f, compute_uv=False)
        assert singular.min() > np.arctan(2)/8
        resp = proj.T @ np.linalg.solve(dyn-z**2*np.eye(2*N), proj)
        if limit is None:
            limit = resp
        assert np.max(abs(resp-limit)) < 1e-10
        lines = (proj.T @ u)**2
        discrepancy = np.max(abs(lines.cumsum(axis=1)-np.arange(1, 2*n+1)/(2*n)))
        assert discrepancy <= 1/n + 1e-12
        weights = u[:N]**2 + u[N:]**2
        q = (weights**2).sum(axis=0)
        if compact:
            assert q.min() >= .25 - 1e-12
        else:
            assert q.max() <= np.max(v**2)/2+1/n+1e-12
        # Independent quadrature after adding a deliberately near-colliding pair.
        y = x.copy()
        y[1] = y[0]+1e-8
        e = .0013
        k = 4*e**2/((y[:, None]-y)**2+4*e**2)
        r = k.sum(axis=0)-1
        te = (k*(weights.T @ weights)).sum()/(2*n)
        lower = max(te/(1+r.max()), te-r.mean(), 0.)
        assert lower <= q.mean()+1e-13 and q.mean() <= te+1e-13
        if n == 31:
            dy = e/8
            grid = np.arange(-1, 3, dy)
            l = (e/np.pi)/((y[:, None]-grid)**2+e**2)
            integ = 2*np.pi*e*dy*np.sum((weights @ l)**2)/(2*n)
            assert abs(integ-te) < 1e-8
        print(n, 'compact' if compact else 'diffuse',
              'lower, Q, upper', np.round([lower, q.mean(), te], 6),
              'discrepancy', round(discrepancy, 6))


for size in [31, 64, 127]:
    run(size)
