"""Tan and Prosen (arXiv:2603.19363v1), Eq. (13) vs Eq. (21) and Fig. 4."""
from math import comb, pi, sqrt
import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
H = np.array([[1, 1], [1, -1]]) / sqrt(2)
TOL = 2e-11


def close(x, y):
    assert np.max(np.abs(x - y)) < TOL


def collision(angle, phase):
    # Eqs. (3), (4), (6), (24). The three Pauli products commute.
    theta = angle * pi / 80
    psi, phi = (1 + sqrt(5))*pi/4, (1 + sqrt(2))*pi/2
    a = np.exp(1j*psi) * np.cos(theta)
    b = np.exp(1j*phi) * np.sin(theta)
    minus = np.array([[a, b], [-b.conjugate(), a.conjugate()]])
    plus = np.diag(np.exp([1j*phase, -1j*phase]))
    U = np.kron(minus, plus)
    for P, j in [(X, pi/4), (Y, pi/4), (Z, 11*pi/160)]:
        U = (np.cos(j)*np.eye(4) - 1j*np.sin(j)*np.kron(P, P)) @ U
    close(U.conj().T @ U, np.eye(4))
    # Eq. (11), axes (output qutrit, output bit, input bit, input qutrit).
    out = np.array([np.kron(p,q) for p in (X,Y,Z) for q in (I,Z)])
    inp = np.array([np.kron(q,p) for q in (I,Z) for p in (X,Y,Z)])
    evolved = U.conj().T @ inp @ U
    coef = np.einsum('aij,bji->ab', out, evolved)/4
    close(coef.imag, 0)
    close(np.einsum('ab,aij->bij', coef.real, out), evolved)
    close(coef.real.T @ coef.real, np.eye(6))
    A = coef.real.reshape(3,2,2,3)
    # Eqs. (19)-(20).
    Q = np.einsum('bx,abci,cy->xyai', H, A, H)
    close(Q[0,1], 0)
    close(Q[1,0], 0)
    R = Q[[0,1],[0,1]]
    for r in R:
        close(r.T @ r, np.eye(3))
        close(np.linalg.det(r), 1)
    return A, R


def pauli_step(c, A):
    # Eq. (13). The last label scatters and appears first.
    return np.einsum('abci,xci->bxa', A, c.reshape(-1,2,3)).reshape(-1,3)


def sign_step(f, R):
    # Eq. (21), in moving coordinates.
    return np.einsum('bai,xbi->bxa', R, f.reshape(-1,2,3)).reshape(-1,3)


def to_sign(c, N):
    for _ in range(N):
        # Transform the first bit, move it to the back of the bit list.
        c = np.einsum('vb,bxi->xvi', H, c.reshape(2,-1,3))
    return c.reshape(-1,3)


def reduced(f, N, h):
    # Group the first and last h bits with the final qutrit.
    W = f.reshape(2**h, 2**(N-2*h), 2**h, 3)
    W = W.transpose(0,2,3,1).reshape(-1, 2**(N-2*h))
    return W @ W.T


def power(r, n):
    t = r
    for _ in range(n-1):
        t = np.kron(t, r)
    return t


def full_turns(R, N, h, m):
    # Exact exterior sum via E[B^(tensor 2m)], evaluated in floating point.
    assert m in (1, 2) and N > 2*h
    M = np.linalg.matrix_power((power(R[0], 2*m)+power(R[1], 2*m))/2, N-2*h)
    order = [j for i in range(2*m) for j in (i, 2*m+i)]
    gram = M.reshape([3]*(4*m)).transpose(order).reshape(9**m, 9**m)
    products = [np.eye(3)]
    for _ in range(h):
        products = [p @ r for p in products for r in R]
    rows = []
    for C in products:
        for D in products:
            if m == 1:
                W = np.einsum('ij,k->ijk', C, D[:,0])
            else:
                W = np.einsum('ij,kl,n->ijkln', C, D @ C, D[:,0])
            rows.append(W.reshape(3,-1))
    L = np.vstack(rows)/(2**h)
    return L @ gram @ L.T


def check_bound(rho, N, h, t):
    m, r = divmod(t, N)
    d = comb(2*m+3, 3)
    bound = d if r <= h else 3*d if r < N-h else comb(2*m+5, 3)
    if m == 0 and r <= N-h:
        bound = min(bound, 3)
    close(rho, rho.T)
    p = np.linalg.eigvalsh(rho)
    close(p.sum(), 1)
    assert p.min() > -TOL
    rank = (p > 1e-12).sum()
    positive = p[p > 1e-15]
    entropy = -positive @ np.log(positive)
    assert rank <= bound and entropy <= np.log(bound)+1e-10
    return rank, bound, max(0., entropy)


def main():
    for angle in (21,39):
        A, R = collision(angle, 0.)
        alt, _ = collision(angle, pi/7)
        close(A, alt)
        print(f"theta = {angle} pi/80   J = 11 pi/160")
        print(" N   h    t   rank   bound   entropy")
        N = 11
        c = np.zeros((2**N,3))
        c[0,0] = 1.
        f = np.zeros_like(c)
        f[:,0] = 2**(-N/2)
        for t in range(91):
            close(to_sign(c,N), f)
            if t in (0,2,3,4,9,10,11,12,15,21,22,23,33,90):
                rank, bound, S = check_bound(reduced(c,N,2), N, 2, t)
                print(f"{N:2}   2  {t:3}   {rank:4}   {bound:5}   {S:.7f}")
            if t in (N,2*N):
                for h in (1,2,3):
                    close(full_turns(R,N,h,t//N), reduced(f,N,h))
            if t < 90:
                c, f = pauli_step(c,A), sign_step(f,R)
        N = 25
        for h in (1,2,3):
            for m in (1,2):
                t = m*N
                rho = full_turns(R,N,h,m)
                rank, bound, S = check_bound(rho,N,h,t)
                print(f"{N:2}   {h}  {t:3}   {rank:4}   {bound:5}   {S:.7f}")
    print("Gate, sector, amplitude, moment, rank and entropy checks passed.")


if __name__ == "__main__":
    main()
