"""Small-ring diagnostics for (P1), (H3), the seam and the free jump formula.

No data, network or filesystem access. Run with Python 3 and NumPy.
These tests concern local identities, not the volume-uniform estimates.
"""
from itertools import combinations, product
from functools import reduce
import numpy as np


def dagger(x):
    return x.conj().T


def commutator(x, y):
    return x @ y - y @ x


def fermions(n):
    dim = 1 << n
    ops = []
    for i in range(n):
        c = np.zeros((dim, dim), dtype=complex)
        for x in range(dim):
            if x & (1 << i):
                c[x ^ (1 << i), x] = (-1)**((x % (1 << i)).bit_count())
        ops.append(c)
    return ops


def ring_test(n=4, j=1.7, eta=17.0):
    sites = range(n)
    f = fermions(n)
    dim = 1 << n
    eye = np.eye(dim)
    z = [2*dagger(c) @ c - eye for c in f]
    P = [{s: (eye+s*z[i])/2 for s in (-1, 1)} for i in sites]
    maj = [op for c in f for op in (c+dagger(c), 1j*(dagger(c)-c))]
    bonds = [(i, (i+1) % n) for i in sites]
    h = -j*sum(dagger(f[i])@f[l]+dagger(f[l])@f[i] for i, l in bonds)
    V = sum(z[i]@z[l] for i, l in bonds)/4
    for x in range(dim):
        y = x ^ 1 ^ (1 << (n-1))
        if y.bit_count() == x.bit_count():
            assert h[y, x] == -j * (-1)**(x.bit_count()-1)

    def basis(degree):
        return [1j**(degree*(degree-1)//2)*reduce(np.matmul, (maj[i] for i in indices))
                for indices in combinations(range(2*n), degree)]

    def L(x, skip=-1):
        return (1j*commutator(h, x) +
                sum((z[i]@x@z[i]-x)/2 for i in sites if i != skip))

    def coordinates(bas, xs):
        return np.array([[np.vdot(q, x)/dim for x in xs] for q in bas])

    def combine(bas, weights):
        return sum(c*q for c, q in zip(weights, bas))

    two = basis(2)
    four = basis(4)
    off = [q for q in four if np.max(abs(q.diagonal())) < 0.5]
    pairs = list(combinations(sites, 2))
    assert len(off) + len(pairs) == len(four)
    RZ = {}
    for i in sites:
        diff = coordinates(two, [q-L(q, i)/eta for q in two])
        rhs = coordinates(two, z)
        sol = np.linalg.solve(diff, rhs)
        for l in sites:
            RZ[i, l] = combine(two, sol[:, l])
    cols = []
    for i, l in pairs:
        cols.append((z[i]@RZ[i,l]+RZ[i,l]@z[i]+z[l]@RZ[l,i]+RZ[l,i]@z[l])/4)
    mat = coordinates(four, cols+[L(q) for q in off])
    coeff = np.linalg.solve(mat, coordinates(four, [V])[:, 0])
    assert np.max(abs(coeff.imag)) < 1e-11
    c = dict(zip(pairs, coeff.real[:len(pairs)]))
    A0 = combine(off, coeff.real[len(pairs):])
    scalar = np.trace(combine(cols, c.values())).real/dim
    B = [sum(c[tuple(sorted((i, l)))]*RZ[i,l] for l in sites if i != l)/2
         for i in sites]

    memories = list(product((-1, 0, 1), repeat=n))
    beta = eta-1
    D = {m: eta*sum(c[i,l]*m[i]*m[l] for i,l in pairs)/2 for m in memories}
    phi = {m: 2*eta*D[m]-scalar for m in memories}
    A = {m: A0+combine(B, m)+D[m]*eye for m in memories}

    def G(vals, m):
        x = vals[m]
        ans = 1j*commutator(h, x)
        for i in sites:
            def new(s):
                return vals[m[:i]+(s,)+m[i+1:]]
            ans += sum(p@new(s)@p for s, p in P[i].items())-x
            ans += beta*(new(0)-x)
        return ans

    error = max(np.linalg.norm(G(A, m)-V+phi[m]*eye, ord=2) for m in memories)
    print(f"{len(memories)} memories, full Fock-space (P1) max residual {error:.3g}")
    assert error < 1e-10
    # Verify the new continuous-age generator separately. The arbitrary
    # pair coefficients need not invert the diagonal system for (G3).
    q = 0.375
    kappa = 1.5/q
    ages = (0.0, 0.137, q, 1.2*q)
    assert n == len(ages)
    g = [max(0, 1-a/q)**2 for a in ages]
    dg = [-2*max(0, 1-a/q)/q for a in ages]
    def age_op(i, age):
        # Integrate the Taylor series against (1-(age+v)/q)^2.
        remain = max(0.0, q-age)
        t = sum(c[tuple(sorted((i, l)))]*z[l] for l in sites if i != l)
        t = kappa*t/(3*q*q)
        val, deriv = 0, 0
        for r in range(40):
            val += remain**3 * t
            deriv -= (r+3)*remain**2 * t
            t = remain*(L(t, i)-t)/(r+4)
        return val, deriv
    start = [age_op(i, 0.0)[0] for i in sites]
    bm, dbm = zip(*(age_op(i, ages[i]) for i in sites))
    Y = sum((z[i]@start[i]+start[i]@z[i])/2 for i in sites)
    def scalar_pair(memory, factor):
        return kappa*sum(c[i,l]*memory[i]*memory[l]*factor[i]*factor[l] for i,l in pairs)
    gerr = 0
    for m in memories:
        d = scalar_pair(m, g)
        dd = kappa*sum(c[i,l]*m[i]*m[l]*(dg[i]*g[l]+g[i]*dg[l]) for i,l in pairs)
        obs = d*eye+combine(bm, m)
        gen = dd*eye+combine(dbm, m)+1j*commutator(h, obs)
        for i in sites:
            gen -= obs
            fresh = g.copy()
            fresh[i] = 1
            for b,p in P[i].items():
                after = m[:i]+(b,)+m[i+1:]
                new = (scalar_pair(after, fresh)*eye+combine(bm, m)
                       -m[i]*bm[i]+b*start[i])
                gen += p@new@p
        gerr = max(gerr, np.linalg.norm(gen-(dd-2*d)*eye-Y, ord=2))
    print(f"Age drift and overwrites (G3), max residual {gerr:.3g}")
    assert gerr < 1e-10
    decomp = {m: np.linalg.eigh(A[m]) for m in memories}

    def expA(m, a):
        w, v = decomp[m]
        return (v*np.exp(a*w))@dagger(v)

    def remainder(y):
        # Real and imaginary parts both equal to y.
        vals = {m: expA(m, -2*y) for m in memories}
        worst = 0.0
        for m in memories:
            b = vals[m]
            r = (G(vals, m)+1j*y*commutator(V, b)
                 + y*(V@b+b@V-2*phi[m]*b))
            left = expA(m, y)
            worst = max(worst, np.linalg.norm(left@r@left, ord=2))
        return worst
    grid = [1e-3, 5e-4, 2.5e-4]
    ratios = [remainder(y)/y**2 for y in grid]
    print("Conjugated (H3) norm / y^2, x=y, y=1e-3 halved twice",
          *(f"{v:.6g}" for v in ratios))
    assert min(ratios) > 0 and max(ratios) < 1.05*min(ratios)


def slater_test(seed=90007):
    rng = np.random.default_rng(seed)
    worst = 0.0
    for n in [2, 4, 8, 16]:
        for _ in range(15):
            q, _ = np.linalg.qr(rng.normal(size=(2*n,n))+1j*rng.normal(size=(2*n,n)))
            proj = q@dagger(q)
            C = proj[n:, n:]
            Z = C@(np.eye(n)-C)
            a = 10**rng.uniform(-3, 1)
            s = a*(1+a)

            def detlog(mat):
                return np.linalg.slogdet(mat)[1]

            def Phi(mat):
                return detlog(np.eye(n)+mat@(np.eye(n)-mat)/s)

            total = 0
            for i in range(n):
                p = proj[i,i].real
                w = proj[n:,i]
                x = np.vdot(w, np.linalg.solve(C+a*np.eye(n), w)).real
                y = np.vdot(w, np.linalg.solve((1+a)*np.eye(n)-C, w)).real
                total += x+y
                rankone = np.outer(w, w.conj())
                d1, d0 = Phi(C-rankone/p)-Phi(C), Phi(C+rankone/(1-p))-Phi(C)
                affinity = np.sqrt((p-x)*(p+y))+np.sqrt((1-p+x)*(1-p-y))
                worst = max(worst, abs(p*np.exp(d1/2)+(1-p)*np.exp(d0/2)-affinity))
                assert -p*d1-(1-p)*d0+1e-9 >= (x+y)**2
                assert affinity <= 1-(x+y)**2/2+1e-9
            worst = max(worst, abs(total-(1+2*a)*np.trace(np.linalg.solve(s*np.eye(n)+Z, Z))))
    print(f"60 Slater projections, affinity and sum-rule max residual {worst:.3g}")
    assert worst < 1e-9


if __name__ == "__main__":
    assert __debug__
    ring_test()
    slater_test()
