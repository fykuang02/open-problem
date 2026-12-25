"""Check complex spectral parameters via cyclic transfer and physical traces.

Run python check_strip.py with NumPy and check_periodic.py in this folder.
The original periodic argument is x = -u. All physical traces are normalized.
"""

import sys
sys.dont_write_bytecode = True
from check_periodic import np, pauli, physical, spin, triple_product


def transfer(n, u):
    d = u*u+n*n/4
    dot = triple_product(pauli[1:], spin(n))
    right = (u+0.5j)*np.eye(2*n)+1j*dot
    left = (u-0.5j)*np.eye(2*n)-1j*dot

    def channel(v):
        def emit(x):
            y = left @ np.kron(np.eye(2), x) @ v
            return np.einsum('aij,jrik->ark', pauli, y.reshape(2, n, 2, n))
        basis = np.eye(n*n).reshape(-1, n, n)
        return np.array([emit(x).reshape(4, -1) for x in basis]).transpose(1, 2, 0)/(2*d)

    h = channel(right)
    g = channel(1j*np.eye(2*n))
    mat = triple_product(h.conj(), h)
    dx = triple_product(h.conj(), g)
    dy = triple_product(g.conj(), h)
    dxy = triple_product(g.conj(), g)

    def squared(length):
        assert length > 0 and length & (length-1) == 0
        r, a, b, e = mat, dx, dy, dxy
        for _ in range(length.bit_length()-1):
            r, a, b, e = r @ r, r @ a+a @ r, r @ b+b @ r, r @ e+e @ r+a @ b+b @ a
        scalar = length*np.trace(g[0]@np.linalg.matrix_power(h[0], length-1))
        return (np.trace(e)-abs(scalar)**2).real

    return squared


def edge(n, u):
    t = (n*n-1)/4
    d = u*u+n*n/4
    numerator = (1j*u+0.5)*d.conjugate()+(u.imag-0.5)*n*n/2+0.5
    return (abs(numerator)**2+t)/abs(d)**4


def check(n, u):
    squared = transfer(n, u)
    exact = physical(n, -u, 4)
    residual = abs(squared(4)-np.vdot(exact, exact)/len(exact))
    assert residual < 1e-8
    if abs(u.imag) == 0.5:
        # Cancel the linear term in F_N using two successive sizes.
        estimate = 2*squared(1024)/1024**2-squared(512)/512**2
        target = edge(n, u)
        error = abs(estimate-target)
        assert error < 1e-7
        result = f'{target:14.10f} {estimate:14.10f} {error:.2e}'
    else:
        result = '             -              -        -'
    print(f'{(n-1)/2:3g} {u:12g} {residual:.2e} {result}')


if __name__ == '__main__':
    print('  s            u   N=4 err    edge theory     edge check    error')
    for dimension in (2, 3, 4):
        for parameter in (0.5j, -0.5j, 1.5+0.5j, 1.5-0.5j, 0.3j, 2+0.7j):
            check(dimension, parameter)
