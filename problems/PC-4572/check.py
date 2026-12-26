"""Local variance formulas and independent full tensor checks. Requires NumPy."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
from math import sqrt, erfc
import numpy as np

ket0, bright, dark = np.eye(3)
ketplus = (bright + dark)/sqrt(2)
ketminus = (bright - dark)/sqrt(2)
sz = np.outer(ketplus, ketplus) - np.outer(ketminus, ketminus)
sx = np.zeros((3, 3))
h = np.kron(sz, sz)
for state in [ketplus, ketminus]:
    k = np.outer(ket0, state)
    h += np.kron(k.T, k) + np.kron(k, k.T)
    sx += (k + k.T)/sqrt(2)
h *= 0.5
p = 0.5


def tensor(seq):
    v = np.array([1.])
    for u in seq:
        v = np.kron(v, u)
    return v


def local_apply(v, N, inds, mat):
    front = tuple(range(len(inds)))
    a = np.moveaxis(v.reshape((3,)*N), inds, front)
    b = (mat @ a.reshape(len(mat), -1)).reshape(a.shape)
    return np.moveaxis(b, front, inds).reshape(-1)


def apply(v, N, R):
    w = np.zeros(v.size, complex)
    for i in range(N):
        w += p*local_apply(v, N, (i,), sx)
        for r in range(1, R+1):
            w += local_apply(v, N, (i, (i+r) % N), h)/R
    return w


def norm2(v):
    return np.vdot(v, v).real


def case(N, R, a):
    assert N > 2*R
    z = tensor([bright]*N)
    exact = -1j*apply(z, N, R)
    tangent = -1j*p*sum(tensor([bright]*i + [ket0] + [bright]*(N-i-1))
                        for i in range(N))
    gram = np.array([[np.vdot(x, y).real/N for x in (tangent, exact)]
                     for y in (tangent, exact)])
    vb = norm2(exact)/N
    det = np.linalg.det(gram)
    assert abs(det - 1/(16*R)) < 1e-10
    assert abs(vb - (0.25 + 1/(4*R))) < 1e-10
    assert abs(np.vdot(z, exact)) < 1e-10
    x = tensor([sqrt(1-a)*bright + 1j*sqrt(a)*dark]*N)
    y = apply(x, N, R)
    vo = norm2(y)/N
    assert abs(np.vdot(x, y)) < 1e-10
    assert abs(vo - (0.25*(1-a)+1/(4*R))) < 1e-10
    even = (x + x.conj())/2
    assert abs(norm2(even) - (1+(1-2*a)**N)/2) < 1e-10
    vi = p**2*np.trace(sx @ sx)/3 + np.trace(h @ h)/(9*R)
    assert abs(vi - (1/6 + 2/(9*R))) < 1e-10
    # Variance of projected control includes finite-volume interference.
    ye = (y + y.conj())/2
    vp = (norm2(ye)/norm2(even) - abs(np.vdot(even, ye)/norm2(even))**2)/N
    print(N, R, "%.8f %.8f %.8f %.8f %.8f" % (vb, vo, vi, det, vp))


if __name__ == "__main__":
    print("N R bright off trace gram_det off_projected (off alpha=0.2)")
    for n, r in [(5, 1), (6, 2), (8, 3), (9, 4), (11, 5)]:
        case(n, r, 0.2)
    print("R=4 limiting single-point Gaussian masses on [4,5]")
    for v in (1/4+1/16, 0.8/4+1/16, 1/6+2/36):
        print("%.9e" % ((erfc(4/sqrt(2*v))-erfc(5/sqrt(2*v)))/2))
