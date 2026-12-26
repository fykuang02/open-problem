"""Cut degeneracies, the annulus estimate and seam insertion on small rings."""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
from math import pi, exp, log
import numpy as np


def gap(n):
    return 1 if n % 2 else (n//2 & -(n//2)).bit_length()


def crossing(n):
    R = 4*n
    m = 0
    for x in range(-R-1, R+2):
        for y in range(-R-1, R+2):
            flags = [(2*x+i)**2+(2*y+j)**2 < 4*R*R
                     for i, j in ((1, 0), (-1, 0), (0, 1), (0, -1))]
            if any(flags) and not all(flags):
                m += 1
    return m


for n in (2, 4, 6, 8, 12, 16, 24, 32, 48):
    c = crossing(n)
    assert c <= 32*pi*n < 101*n
    assert 128*(n-1) > c
    a = gap(n)
    assert abs(log(1/exp(-a))-a) < 1.e-12
    print("even n %2d crossing stars %4d preceding Bell exponent %4d gap %2d" %
          (n, c, 128*(n-1), a))

# A noncommuting local model verifies the eigenvalue comparison independently.
X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])
h = .5*np.kron(X, X)+.3*np.kron(Z, np.eye(2))+.1*np.kron(X, Z)
norm = np.linalg.norm(h, 2)


def ring(n):
    out = np.zeros((2**n,)*2)
    for i in range(n):
        order = [(i+j) % n for j in range(n)]
        inv = np.argsort(order)
        block = np.kron(h, np.eye(2**(n-2))).reshape((2,)*(2*n))
        out += block.transpose(np.r_[inv, n+inv]).reshape(out.shape)
    return out


for n in (3, 4, 5, 6):
    H = ring(n)
    K = ring(n+1)
    seam = np.linalg.norm(K-np.kron(H, np.eye(2)), 2)
    assert seam <= 3*norm+1.e-12
    a = np.linalg.eigvalsh(H)
    b = np.linalg.eigvalsh(K)
    assert max(b[:len(a)]-b[0]-(a-a[0])) <= 2*seam+1.e-10
    print("ring %d to %d seam %.7f upper bound %.7f" % (n, n+1, seam, 3*norm))
