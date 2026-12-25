"""Small-spin checks of arXiv:1506.05049 in the Pauli convention.

Python 3 and NumPy. We differentiate in the printed complex variables,
holding tau fixed. The adjoint of the primed transfer matrix contributes
a minus sign to the printed mixed derivative in (17).
"""

import os
for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np

pauli = np.array([np.eye(2), [[0, 1], [1, 0]],
                  [[0, -1j], [1j, 0]], np.diag([1, -1])])


def spin(n):
    s = (n-1)/2
    z = np.arange(s, -s-1, -1)
    up = np.diag(np.sqrt(s*(s+1)-z[1:]*(z[1:]+1)), 1)
    return [(up+up.T)/2, (up-up.T)/(2j), np.diag(z)]


def triple_product(a, b):
    return sum(np.kron(x, y) for x, y in zip(a, b))


def pair(n, u, sign):
    # (11)-(13) and the derivative in the second spectral parameter.
    t = spin(n)
    tau = -u*u-n*n/4
    mu, lam = 1j*u-sign/2, 1j*u+sign/2
    a = [np.kron(x, np.eye(n)) for x in t]
    b = [np.kron(np.eye(n), x) for x in t]
    im = np.eye(n*n)
    blocks = [mu*lam*im+triple_product(t, t)]
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        blocks.append(lam*a[i]+mu*b[i]+1j*(a[j]@b[k]-a[k]@b[j]))
    blocks = np.array(blocks)/tau
    deriv = np.array([mu*im]+a)/tau

    # End(V) is mapped to two spins by X -> (X tensor I)|singlet>.
    # In the normalized basis sqrt(n) E_ij this is a unitary matrix.
    y = np.diag((-1.)**np.arange(n))[:, ::-1]
    change = np.kron(np.eye(n), y.T)
    singlet = y.ravel()/np.sqrt(n)
    lax = ((u+0.5j)*np.eye(2*n)+1j*triple_product(pauli[1:], t))/np.sqrt(-tau)
    channel = np.empty_like(blocks)
    for col, x in enumerate(im.reshape(n*n, n, n)):
        z = lax.conj().T @ np.kron(np.eye(2), x) @ lax
        channel[:, :, col] = np.einsum('aij,jrik->ark', pauli,
                                         z.reshape(2, n, 2, n)).reshape(4, -1)/2
    if sign > 0:
        channel = channel.conj().transpose(0, 2, 1)
        channel[1:] *= -1
    residual = np.max(abs(change.T @ blocks @ change-channel))
    assert residual < 1e-12
    return blocks, deriv, singlet, residual


def physical(n, u, length):
    # Form (4),(7) directly on the physical Hilbert space.
    t = spin(n)
    dot = triple_product(pauli[1:], t)
    def transfer(lam):
        site = (lam*np.eye(2*n)+dot).reshape(2, n, 2, n)
        dsite = np.eye(2*n).reshape(2, n, 2, n)
        def step(x, l):
            d = x.shape[0]*2
            return np.einsum('iajb,kblc->ikajlc', x, l).reshape(d, n, d, n)
        x = np.eye(n).reshape(1, n, 1, n)
        dx = np.zeros_like(x)
        for _ in range(length):
            dx, x = step(dx, site)+step(x, dsite), step(x, site)
        return np.trace(x, axis1=1, axis2=3), np.trace(dx, axis1=1, axis2=3)
    left, _ = transfer(1j*u-0.5)
    _, right = transfer(1j*u+0.5)
    x = left @ right / (-u*u-n*n/4)**length
    return x-np.eye(len(x))*np.trace(x)/len(x)


def check(n, m, u, v):
    l, dl, a, e1 = pair(n, u, -1)
    r, dr, b, e2 = pair(m, v, +1)
    mat = triple_product(l, r)
    dx, dy = triple_product(dl, r), triple_product(l, dr)
    dxy = triple_product(dl, dr)
    singlet = np.kron(a, b)
    assert np.linalg.norm(mat @ singlet-singlet) < 1e-12
    assert np.linalg.norm(singlet @ mat-singlet) < 1e-12
    eig = np.linalg.eigvals(mat)
    i = np.argmin(abs(eig-1))
    assert abs(eig[i]-1) < 1e-11
    radius = max(abs(np.delete(eig, i)))
    assert radius < 1-1e-9

    # Compare the literal RHS of (17) with the physical trace from (7).
    power = np.linalg.matrix_power
    err = 0
    for length in (3, 4):
        x, y = physical(n, u, length), physical(m, v, length)
        gram = np.vdot(x, y)/len(x)
        literal = length*np.trace(dxy @ power(mat, length-1))
        for i in range(length-1):
            literal += length*np.trace(dx @ power(mat, i) @ dy @ power(mat, length-2-i))
        literal -= (length**2*np.trace(dl[0] @ power(l[0], length-1)) *
                    np.trace(dr[0] @ power(r[0], length-1)))
        err = max(err, abs(gram+literal))
    assert err < 1e-10

    # Mixed derivative of log of the simple eigenvalue, then adjoint sign.
    p = np.outer(singlet, singlet)
    reduced = np.linalg.inv(np.eye(len(mat))-mat+p)-p
    def mean(z):
        return singlet @ z @ singlet
    kernel = mean(dx)*mean(dy)-mean(dxy+dx @ reduced @ dy+dy @ reduced @ dx)
    lo, hi = (m-n)/2, (m+n)/2
    xs = lo+np.arange(1, n)
    kappa = np.sum(xs*(xs**2-lo**2)*(hi**2-xs**2)/(xs**2+(u-v)**2))/(n*m)
    target = kappa/((u*u+n*n/4)*(v*v+m*m/4))
    assert abs(kernel-target) < 1e-11
    print(f'{(n-1)/2:3g} {(m-1)/2:3g} {u:6g} {v:6g} {radius:.8f} '
          f'{max(e1,e2):.2e} {err:.2e} {target:.8f} {abs(kernel-target):.2e}')


if __name__ == '__main__':
    print('  s   S      u      v  subradius  blocks  (7)+(17)   density  (23) error')
    for n, m in [(2, 2), (2, 3), (2, 4), (3, 3), (3, 4), (3, 5)]:
        for u, v in [(0, 0), ((n-1)/2, (m-1)/2), (-0.75, 0.25)]:
            check(n, m, u, v)
