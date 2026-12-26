"""One electron of each spin on a periodic interacting four-by-four square."""
import numpy as np
from scipy.special import ndtr

L, tp, beta = 4, -.31, 1.5
V = L*L
q = 2*np.pi/L
A = 2*(1+2*abs(tp))+1
s = A*q
dirs = np.array([[1, 0], [0, 1], [1, 1], [1, -1]])
t = np.array([1, 1, tp, tp])
ij = np.indices((L, L)).reshape(2, V)
eye = np.eye(V)


def lift(x):
    return np.kron(x, eye) + np.kron(eye, x)


shifts = [np.roll(np.arange(V).reshape(L, L), -d, axis=(0, 1)).ravel()
          for d in dirs]
T = np.array([eye[:, perm] for perm in shifts])
hop = -sum(a*(x+x.T) for a, x in zip(t, T))
J = np.array([1j*a*lift(x-x.T)/V for a, x in zip(t, T)])
I = J[0]+J[2]+J[3]
H = lift(hop)+7*np.diag(eye.ravel())
eig, z = np.linalg.eigh(H)
p = np.exp(-beta*(eig-eig.min()))
p /= p.sum()
rho = (z*p) @ z.T
x, v = np.linalg.eigh(I)
r = v.conj().T @ rho @ v
P = ij[0, :, None]+ij[0, None, :]
mid = (x[:, None]+x[None, :])/2
blur = np.exp(-(x[:, None]-x[None, :])**2/(8*s**2))
out = np.zeros_like(I)
weights = []
for m in range(-11, 12):
    prob = ndtr(m+.5-mid/s)-ndtr(m-.5-mid/s)
    part = v @ (r*prob*blur) @ v.conj().T
    weights.append(part.trace().real)
    twist = np.exp(-1j*m*q*P.ravel())
    out += twist[:, None]*part*twist.conj()[None, :]
    if m in [-1, 1]:
        diff = twist.conj()[:, None]*H*twist[None, :] - H + V*m*q*I
        assert np.linalg.eigvalsh(diff).max() <= A*V*(m*q)**2/2


def entropy(w):
    w = np.asarray(w)
    w = w[w > 0]
    return -np.dot(w, np.log(w))


assert abs(sum(weights)-1) < 1e-12
de = ((out-rho) @ H).trace().real
ds = entropy(np.linalg.eigvalsh(out))-entropy(p)
assert -entropy(weights)-1e-12 <= ds <= beta*de+1e-12
avg = v @ (r*blur) @ v.conj().T
comm = I @ H-H @ I
change = abs(((avg-rho) @ H).trace())
cap = max(abs(np.linalg.eigvalsh(I @ comm-comm @ I)))/(8*s**2)
assert change <= cap+1e-12
print(f"measurement energy cost {change:.8f} bound {cap:.8f}")
print(f"entropy change {ds:.8f} feedback energy cost {de:.8f}")
print(f"transport second moment {np.real((rho @ I @ I).trace()):.8f}")
# Independent straight current paths, integrated by midpoint quadrature.
u = (np.arange(256)+.5)/256
for p, m in [(.12, -.08), (-.04, .21)]:
    j = np.array([-p-m, -p+m, p, m])
    assert np.max(abs(dirs.T @ j)) < 1e-14
    def power(a, b):
        phase = np.exp(-2j*np.pi*np.outer(u, dirs @ [a, b]))
        return np.linalg.norm(dirs.T @ (j*phase.mean(0)))**2
    axial = power(1, 0)+power(0, 1)
    diagonal = power(1, 1)+power(1, -1)
    assert abs(axial-diagonal) < 1e-14 and power(2, 1) < 1e-25
    print(f"axial {axial:.6f} diagonal {diagonal:.6f} generic dark")
