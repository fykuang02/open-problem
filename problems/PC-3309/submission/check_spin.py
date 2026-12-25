"""Independent small-ring checks of the bond algebra in solution.md.

The time evolution uses laboratory-frame exchange permutations. No fit to
a decay time is made. Run with python -B -I check_spin.py.
"""
import math
import sys
import numpy as np
import scipy
from scipy.sparse import csr_matrix, eye
from scipy.sparse.linalg import expm_multiply

a = np.array([[0., 1.], [0., 0.]])
D = a.T @ a
X, Y, Z = (a + a.T)/2, (a - a.T)/(2j), np.eye(2)/2 - D
sing = np.array([0., 1., -1., 0.])/math.sqrt(2)
P = np.outer(sing, sing)
B = np.outer(sing, [0., 0., 0., 1.])
kron = np.kron
largest = {}


def check(name, diff):
    err = float(np.max(np.abs(diff)))
    if not err < 2e-11:
        raise AssertionError((name, err))
    largest[name] = max(largest.get(name, 0.), err)


def bound(name, lhs, rhs):
    if not lhs <= rhs + 2e-11:
        raise AssertionError((name, lhs, rhs))


def apply(v, mat, axes):
    # First tensor index is the most significant bit.
    L = v.size.bit_length() - 1
    target = list(range(len(axes)))
    t = np.moveaxis(v.reshape([2]*L), axes, target)
    w = mat @ t.reshape(len(mat), -1)
    return np.moveaxis(w.reshape(t.shape), target, axes).reshape(-1)


def rotation(v, q, L):
    for j in range(L):
        cs, sn = math.cos(q*j/2), math.sin(q*j/2)
        v = apply(v, np.array([[cs, -sn], [sn, cs]]), [j])
    return v


def lab_hamiltonian(L):
    # S_i dot S_j = Swap_ij/2 - I/4.
    dim = 1 << L
    rows = np.arange(dim)
    H = -L*eye(dim, format="csr")/4
    for i in range(L):
        j = (i+1) % L
        flip = ((rows >> i) ^ (rows >> j)) & 1
        cols = rows ^ ((flip << i) | (flip << j))
        H += csr_matrix((np.full(dim, .5), (rows, cols)), shape=H.shape)
    return H


def ring(L, sign):
    q = 2*math.pi/L
    c, s = math.cos(q), math.sin(q)
    d, A = 1-c, (1+c)/2
    u = math.sqrt(d/A)
    K = (8+(1+math.sqrt(5))/2)/5
    H = lab_hamiltonian(L)
    init = np.zeros(1 << L, dtype=complex)
    init[0] = 1.
    init = rotation(init, q, L)
    h = c*(np.eye(4)/4-P)+d*kron(Y, Y)+s*(kron(X, Z)-kron(Z, X))
    num = np.array([i.bit_count()/L for i in range(1 << L)])
    for t in (0., 1., 6., 15.):
        lab = expm_multiply((-1j*sign*t)*H, init)
        psi = rotation(lab, -q, L)
        Hpsi = rotation(H @ lab, -q, L)
        check("rotated generator", Hpsi-sum(apply(psi, h, [j, (j+1)%L]) for j in range(L)))
        check("translation", np.rollaxis(psi.reshape([2]*L), L-1).ravel()-psi)
        n = np.vdot(psi, num*psi).real
        ndot = 2*np.vdot(num*psi, -1j*sign*Hpsi).real
        contrast = 2*sum(np.vdot(lab, apply(lab, math.sin(q*j)*X+math.cos(q*j)*Z, [j]))
                         for j in range(L))/L
        check("contrast", contrast-(1-2*n))
        if t == 0.:
            # The tau^2 coefficient of 1-C. The all-up state has N=0.
            check("curvature", 2*np.vdot(Hpsi, num*Hpsi)-d*d/4)

        def ev(mat, axes=(0, 1)):
            return np.vdot(psi, apply(psi, mat, axes))

        b = ev(kron(D, D)).real
        p = n-b
        e = max(0., ev(P).real)
        R = ev(kron(a, a))
        w = math.sqrt(2)*s*ev(B)/d
        x2 = A*e/d
        check("energy (3)", x2-(p-R.real)/2+w.real)
        check("derivative (3)", sign*ndot-d*(R.imag+w.imag))
        p2 = n-ev(kron(D, D), (0, 2)).real
        v = min(b, 4*p2)
        bound("three-site projector", ev(P, (0, 2)).real, 4*e)
        bound("odd current", abs(w)**2, 4*v*x2)
        bound("(5)", abs(ndot)/d, 2*v+p/2+math.sqrt(5)*abs(R)/2)
        for k in range(1, L-1):
            axes = (0, k+1)
            diff = abs(ev(kron(a, a), axes)-R)
            bound("(6) pair", diff, math.sqrt(2*e)*(2*k*math.sqrt(n)+math.sqrt(k)))
            diff = abs(ev(kron(D, D), axes)-b)
            bound("(6) mixed", diff, 2*k*math.sqrt(n*e))
        for m in range(1, L):
            M = m-1
            rhs = p+1/(2*m)+math.sqrt(e)*((2+2*math.sqrt(2))*M*math.sqrt(n)+math.sqrt(2*M))
            bound("(7)", abs(R), rhs)
        y = math.sqrt(n+u)
        bound("(8)", abs(R), p+9*math.sqrt(u)*y)
        bound("rate", abs(ndot), d*(K*n+13*math.sqrt(u)*y))
        bound("(1)", n, u*(((1+13/K)*math.exp(K*d*t/2)-13/K)**2-1))
        print(f"L={L} sign={sign:+d} tau={t:4.1f} C={contrast.real:.10f} dn/dtau={ndot:.10f}")


def main():
    print("Python", sys.version.split()[0], "NumPy", np.__version__, "SciPy", scipy.__version__)
    check("F_X", kron(D, X)-kron(X, D)+(B+B.T)/math.sqrt(2))
    check("F_Y", kron(D, Y)-kron(Y, D)-1j*(B-B.T)/math.sqrt(2))
    check("raising difference", kron(np.eye(2), a)-kron(a, np.eye(2))
          -math.sqrt(2)*(np.outer([1., 0., 0., 0.], sing)-B))
    # Full three-site operator inequality, testing every state on three spins.
    basis = np.eye(8)
    outer = np.column_stack([apply(z, P, (0, 2)) for z in basis])
    psd = 2*(kron(np.eye(2), P)+kron(P, np.eye(2)))-outer
    check("projector spectrum", np.linalg.eigvalsh(psd)-np.array([0.]*6+[3.]*2))
    for L in (13, 14):
        for sign in (1, -1):
            ring(L, sign)
    for name, err in sorted(largest.items()):
        print(f"max error {name} = {err:.3e}")
    coeff = 10/(8+(1+math.sqrt(5))/2)
    print(f"q units = {coeff:.10f}, wavelength units = {coeff/(4*math.pi**2):.10f}")
    print("PASS. Local consistency checks only. No official checker or asymptotic fit.")


if __name__ == "__main__":
    main()
