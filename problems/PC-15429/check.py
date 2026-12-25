"""Signed early crossing test with the diagonal and oscillatory parts of C kept."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq

rng = np.random.default_rng(15429)


def sample(h):
    L = len(h)
    basis = np.array([i for i in range(2**L) if i.bit_count() == L//2])
    z = 1-2*((basis[:, None] >> np.arange(L)) & 1)
    zz = (z*np.roll(z, -1, axis=1)).mean(axis=1)
    energy = z @ h/2 + L*zz/4
    D = len(z)
    H = np.diag(energy)
    for i in range(L):
        j = (i+1) % L
        a = np.flatnonzero(z[:, i] != z[:, j])
        b = np.searchsorted(basis, basis[a] ^ ((1 << i) + (1 << j)))
        H[b, a] += 0.5
    E, V = eigh(H)
    gaps = np.sort((E[:, None]-E)[np.tril_indices(D, -1)])
    assert gaps.min() > 1e-10 and np.diff(gaps).min() > 1e-10
    F = V**2
    near = np.argsort(abs(energy-energy.mean()))[:max(1, D//10)]
    p = np.stack([np.full(D, 1/D), np.bincount(near, minlength=D)/len(near)])
    mbar = F @ (F.T @ z)
    ibar = p @ (mbar*z).mean(axis=1)
    zzbar = p @ (F @ (F.T @ zz))
    assert abs(zzbar[0]+1/(L-1)) < 1e-12
    assert abs(ibar[0]-(F.T @ z).ravel().dot((F.T @ z).ravel())/(D*L)) < 1e-12
    a = (1-p @ zz)/2
    # Exact dephasing for a simple spectrum with nonrepeating positive gaps.
    M = np.array([V.T @ (V*f[:, None]) for f in z.T])
    off = (M*np.roll(M, -1, axis=0)).mean(axis=0)
    off2 = (M**2).mean(axis=0)
    np.fill_diagonal(off, 0)
    np.fill_diagonal(off2, 0)
    R = np.array([F.T @ (w[:, None]*F) for w in p])
    cbar = (zzbar-p @ (mbar*np.roll(mbar, -1, axis=1)).mean(axis=1)
            - (R*off).sum(axis=(1, 2)))
    memory = p @ (mbar**2).mean(axis=1) + (R*off2).sum(axis=(1, 2))
    assert np.all(abs(cbar-zzbar) <= memory + 1e-12)
    # Independent plateau bound for the full product ensemble.
    Hvar = E.var()
    lam = L/(L-1)*(h-h.mean())/(2*Hvar)
    assert max(abs((energy-energy.mean()) @ z / D - lam*Hvar)) < 1e-12
    mazur = (lam**2).mean()*Hvar
    B = (lam**2).mean()*energy.var()
    cross = (lam*np.roll(lam, -1)).mean()*energy.var()
    ipr = (F**2).sum()/D
    assert ibar[0] >= mazur-1e-12
    bound = ibar[0]-mazur+ipr
    dephased = mbar-(energy-energy.mean())[:, None]*lam
    residual = np.mean(dephased**2)+(R[0]*off2).sum()
    assert -1e-12 < residual < bound+1e-12
    assert abs(cbar[0]-zzbar[0]+cross) <= 2*np.sqrt(B*bound)+bound+1e-12
    var_formula = L*(1-1/(L-1)**2)/16 + L*h.var()*L/(4*(L-1))
    assert abs(energy.var()-var_formula) < 1e-12
    assert abs(Hvar-var_formula-L**2/(8*(L-1))) < 1e-12
    ia, ib = np.tril_indices(D, -1)
    freqs = E[ia]-E[ib]
    freq_weights = []
    for w in p:
        T = np.array([V.T @ (V*(f*w)[:, None]) for f in z.T])
        spec = (T*M).mean(axis=0)
        freq_weights.append(2*spec[ia, ib])
    freq_weights = np.array(freq_weights)
    assert np.allclose(freq_weights.sum(axis=1), 1-ibar)
    assert np.allclose(freq_weights @ (freqs**2), 2*a)

    def signals(t):
        U = (V*np.exp(-1j*t*E)) @ V.T
        W = abs(U)**2
        m = W @ z
        C = p @ (W @ zz-(m*np.roll(m, -1, axis=1)).mean(axis=1))
        I = p @ (m*z).mean(axis=1)
        if t == 0.001:
            assert np.all(abs(C/t**2+a) < 4e-6)
            assert np.all(abs((I-1)/t**2+a) < 4e-6)
        return C, I

    signals(0.001)
    assert np.allclose(signals(1.37)[1], ibar+freq_weights @ np.cos(1.37*freqs))
    return np.array([a, cbar, zzbar, memory, ibar]), signals, freqs, freq_weights


print("W=0.5, eight draws per L, signed C(t), oscillatory plateau included")
print(" L group        a        Cbar      ZZbar     memory    Ibar     t_quad   t_C       t_I")
for L in (6, 8, 10):
    data = [sample(rng.uniform(-0.5, 0.5, L)) for _ in range(8)]
    stats = np.mean([r[0] for r in data], axis=0)
    freqs = np.concatenate([r[2] for r in data])
    weights = np.hstack([r[3] for r in data])/len(data)
    for j, name in enumerate(("all", "center")):
        a, cbar = stats[:2, j]
        assert cbar < 0
        t_quad = np.sqrt(-cbar/a)

        def difference(t):
            return np.mean([r[1](t)[0][j] for r in data])-cbar

        right = 1.6*t_quad
        assert difference(0) > 0 > difference(right)
        root = brentq(difference, 0, right)
        assert abs(difference(root)) < 1e-11
        def spin(t):
            return weights[j] @ np.cos(t*freqs)

        high = next(k/20 for k in range(1, 2001) if spin(k/20) < 0)
        spin_root = brentq(spin, high-0.05, high)
        assert abs(spin(spin_root)) < 1e-11
        vals = [*stats[:, j], t_quad, root, spin_root]
        print(f"{L:2} {name:6}  " + " ".join(f"{x:9.5f}" for x in vals))
print("Curvatures, plateau inequalities and crossing brackets passed.")
