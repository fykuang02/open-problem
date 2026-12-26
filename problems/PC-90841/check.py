"""Independent four-spin checks."""
import os
for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[k] = "1"
from functools import reduce
from itertools import permutations
import numpy as np
from numpy.linalg import norm, eigvalsh

ops = 0.5*np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
S = [[reduce(np.kron, [s if i == j else np.eye(2) for j in range(4)])
      for s in ops] for i in range(4)]


def dot(i, j):
    return sum(a@b for a, b in zip(S[i], S[j]))


s = np.array([0, 1., -1., 0])/np.sqrt(2)
t = np.array([0, 1., 1., 0])/np.sqrt(2)
ss = np.kron(s, s)
tt = (np.eye(16)[3]+np.eye(16)[12]-np.kron(t, t))/np.sqrt(3)
u = np.stack([ss, tt], axis=1)
for name, f in (("square", {0: 1}), ("triangular", {-1: 1, 0: 1, 1: 1/8}),
                ("five shells", {0: 1, -1: 1, 1: 1, 2: .5, -2: .5})):
    for m in range(5):
        x, y, z = [f.get(j, 0.) for j in (m, m+1, m-1)]
        D = 2*x-y-z
        H = dot(0, 1)+dot(2, 3)+x*(dot(0, 2)+dot(1, 3))+y*dot(0, 3)+z*dot(1, 2)
        B = u.T@H@u
        assert norm(H@u-u@B) < 1e-12
        assert np.allclose(np.diag(B), [-1.5, 0.5-(2*x+y+z)/2])
        assert abs(abs(B[0, 1])-np.sqrt(3)*abs(D)/4) < 1e-12
        if D:
            print(name, "m", m, "second difference", D, "cell energy/site", f"{eigvalsh(B)[0]/4:.9f}")
            assert eigvalsh(B)[0]/4 < -3/8
            break
    else:
        raise AssertionError("no useful displacement")

for y in (2, 3):
    F = sum((1 if (j-i) % 3 == 1 else -1)*S[0][i]@S[1][j]@S[y][k]
            for i, j, k in permutations(range(3)))
    for i in (0, 1):
        h = dot(i, 2)
        val = ss@(h@F-F@h)@ss
        pred = (-1)**i*(2j/3)*(ss@dot(0, 1)@ss)*(ss@dot(2, y)@ss)
        assert abs(val-pred) < 1e-12
        print("coincident", y == 2, "endpoint", i, "imaginary expectation", f"{val.imag:.6f}")
