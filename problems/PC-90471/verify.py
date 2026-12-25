"""Deterministic finite-frame consistency tests. Requires NumPy."""
import numpy as np

rng = np.random.default_rng(90471)
biggest = {}
tested = 0
def equal(name, a, b):
    x, y = np.asarray(a), np.asarray(b)
    delta = np.max(np.abs(x-y))
    err = delta / (1 + max(np.max(np.abs(x)), np.max(np.abs(y))))
    biggest[name] = max(biggest.get(name, 0.), err)
    assert err < 2e-8, (name, err)


def case(L, s, mode, d):
    global tested
    tested += 1
    n = L // 2
    orth, _ = np.linalg.qr(rng.normal(size=(L, L)))
    if mode == 0:
        orth = np.eye(L)[:, rng.permutation(L)]
    U, V = orth[:, :n], orth[:, n:]
    P = U @ U.T
    I = np.eye(L)
    Q = I-P
    H = rng.normal(size=(L, L))
    F = H-H.T
    X = np.zeros((L, L))
    Z0 = rng.normal(size=(d, d))
    X[:d, :d] = (Z0+Z0.T)/2
    if mode == 1:
        X = np.diag(X.diagonal())
    off = X-np.diag(X.diagonal())
    B0 = X @ F-F @ X-off
    left, z, right = np.linalg.svd(U.T @ X @ V)
    U, V = U @ left, V @ right.T
    M = U.T @ X @ V
    equal("singular basis", M, np.diag(z))
    r = 1/(s+z*z)
    R = np.diag(r)
    aweights = r*z*z
    N = aweights.sum()
    # Direct differentiation of the frame equation at gamma=1.
    AU, AV = F @ U, F @ V
    second_P = 0
    second_M = 0
    direct_hessian = 0.
    predicted_M = U.T @ B0 @ V
    predicted_phi = 2*np.trace(R @ M.T @ predicted_M)
    loc = 0.
    diss = 0.
    linear_sum = 0.
    for j in range(L):
        u, v = U[j], V[j]
        a, b, h = np.outer(u,u), np.outer(v,u), np.outer(v,v)
        rho = u @ u
        DU = V @ b
        DV = -U @ b.T
        AU += DU @ a - .5*U @ b.T @ b
        AV += -U @ a @ b.T - .5*V @ b @ b.T
        second_P += DU @ DU.T
        second_M += DU.T @ X @ DV
        E = np.outer(I[j], I[j])
        equal("projection diffusion", DU @ U.T+U @ DU.T, Q @ E @ P+P @ E @ Q)
        x, y = U.T @ off[:,j], V.T @ off[:,j]
        J = np.outer(u,y)-np.outer(x,v)
        Z = M @ h-a @ M
        W = DU.T @ X @ V+U.T @ X @ DV
        equal("matrix diffusion", W, Z+J)
        def hess(w):
            w2 = M.T @ w+w.T @ M
            return np.trace(R @ w.T @ w) - .5*np.trace(R @ w2 @ R @ w2)
        direct_hessian += hess(W)
        D = -.5*(a @ a @ M+M @ h @ h)-b.T @ M.T @ b.T
        T = (.5+rho)*np.outer(u,y)+(.5-rho)*np.outer(x,v)
        predicted_M += D+T
        A, B, C = aweights @ (u*u), aweights @ (v*v), (r*z) @ (u*v)
        al, be = (r*z) @ (u*y), (r*z) @ (x*v)
        delta = aweights @ (v*y+u*x)
        l0 = -2*(A*A+B*B+2*s*C*C)
        l1 = al-be+4*(A*al+B*be-C*delta)
        linear_sum += al-be
        equal("L0", 2*np.trace(R @ M.T @ D)+hess(Z), l0)
        equal("L1", 2*np.trace(R @ M.T @ T)+hess(W)-hess(Z)-hess(J), l1)
        equal("potential diffusion", 2*np.trace(R @ M.T @ W), 2*(B-A+al-be))
        predicted_phi += l0+l1+hess(J)
        loc += (A+B)*(j < d)
        diss += A*A+B*B
    equal("linear cancellation", linear_sum, 0.)
    equal("projection drift", AU @ U.T+U @ AU.T+second_P,
          F @ P-P @ F+np.diag(P.diagonal())-P)
    actual_M = AU.T @ X @ V + U.T @ X @ AV + second_M
    equal("matrix drift", actual_M, predicted_M)
    equal("potential drift", 2*np.trace(R @ M.T @ actual_M)+direct_hessian, predicted_phi)
    assert loc >= N-1e-8
    assert 2*d*diss >= N*N-1e-8
    # Nonorthogonal projector with prescribed image.
    K = P+U @ rng.normal(size=(n,n)) @ V.T
    chi = np.diag(np.arange(L) < d)
    equal("oblique compression", Q @ (chi @ K-K @ chi) @ P, Q @ chi @ P)
    sing = np.linalg.svd(Q @ chi @ P, compute_uv=False)
    eig = np.linalg.eigvalsh(chi @ P @ chi)
    equal("cut spectrum", np.sort(sing**2), np.sort(eig*(1-eig)))


if __name__ == "__main__":
    assert __debug__
    for L in [4, 6, 10, 16, 24]:
        for mode in range(3):
            for s in [.0005, .01, .5, 1., 20.]:
                for d in sorted({1, max(2,L//2-1), L//2+1, L}):
                    case(L, s, mode, d)
    print("frames", tested)
    print("Largest absolute residual divided by 1 + larger entry norm")
    for key, value in sorted(biggest.items()):
        print(key, format(value, ".3g"))
    print("All projection and localization checks passed.")
