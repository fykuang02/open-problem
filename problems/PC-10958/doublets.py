"""Finite periodic word checks of the local sectors in Section 2B."""
import numpy as np

delta = 1.6
omega = np.hypot(2., delta)
print("L dim w w_prime max_precession_error max_D_return_error")
for L in (8, 10, 12):
    words = np.arange(2**L)
    words = words[(words & ((words << 1) | (words >> (L-1)))) == 0]
    D = len(words)
    X = (words[:, None] >> np.arange(L)) & 1
    W = X[:, -1]+X[:, 1] == 0
    Wp = W & (X[:, 3] == 0)
    assert W.mean() >= .25 and Wp.mean() >= .125
    err, ret = 0., 0.
    for model in "DF":
        local = []
        for j in range(L):
            f = X[:, j-1]+X[:, (j+1) % L] == 0
            if j % 2:
                f &= X[:, j-2]+X[:, (j+2) % L] == 2
            elif model == "F":
                f &= X[:, (j+3) % L] == 1
            h = np.diag(delta*X[:, j])
            h[f, np.searchsorted(words, words[f] ^ (1 << j))] = 1.
            assert np.array_equal(h, h.T)
            assert not h[np.ix_(W, ~W)].any() and not h[np.ix_(Wp, ~Wp)].any()
            local.append(h)
        H = sum(local)
        P = W if model == "D" else Wp
        A = P[:, None]*(local[0]-delta*.5*np.eye(D))
        assert np.allclose(A@H, H@A)
        norm = np.sum(A*A)/D
        assert np.isclose(norm, P.mean()*(delta**2/4+(model=="D")))
        assert np.isclose(norm, np.sum(A*local[0])/D)
        if model == "F":
            assert not H[0].any()
            continue
        E, V = np.linalg.eigh(H)
        op = V.T@(W[:, None]*(local[0]-np.diag(delta*X[:, 0])))@V
        for t in (.35, 1.2, 2*np.pi/omega):
            corr = np.sum(op**2*np.cos(t*(E[:, None]-E)))/D
            err = max(err, abs(corr-W.mean()*(4+delta**2*np.cos(omega*t))/omega**2))
            prob = abs(V[0]**2 @ np.exp(-1j*E*t))**2
            ret = max(ret, abs(prob-(1-4*np.sin(omega*t/2)**2/omega**2)**(L//2)))
    assert max(err, ret)<1e-10
    print(f"{L:2d} {D:3d} {W.mean():.6f} {Wp.mean():.6f} {err:.3e} {ret:.3e}")
