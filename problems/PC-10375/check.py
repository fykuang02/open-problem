"""Test energy cancellation and boundary observability. Requires NumPy."""
import numpy as np

def checkerboard(width, rows, eta):
    h = np.zeros((rows * width,) * 2, complex)
    for y in range(rows):
        for x in range(width):
            j = y * width + x
            u = np.exp((1 if (x + y) % 2 == 0 else -1) * 1j * np.pi / 4)
            if x + 1 < width:
                h[j, j+1] = u.conjugate()
            if y + 1 < rows:
                h[j, j+width] = u
                if x + 1 < width and (x + y) % 2 == 0:
                    h[j, j+width+1] = h[j+1, j+width] = eta
    return h + h.conj().T

width, rows, modes = 4, 3, 3
n = width * rows
for eta in (1., .9):
    h = checkerboard(width, rows, eta)
    ranks = [int(np.linalg.matrix_rank(h[i:i+width,i+width:i+2*width]))
             for i in range(0, n-width, width)]
    assert ranks == ([2, 3] if eta == 1 else [4, 4])
    print("diagonal ratio", eta, "row ranks", ranks)

rng = np.random.default_rng(507)
z = rng.normal(size=(n, modes)) + 1j * rng.normal(size=(n, modes))
pump = np.zeros_like(z)
pump[1, 1] = 1.7
extra = np.zeros((n, 1))
extra[1] = .25
kappa = .12
disp = np.array([.07, 0, .07])
t = np.arange(11) * (2*np.pi/11)
waves = np.exp(1j * np.outer(np.arange(-1,2), t))
field = z @ waves
g = (abs(field)**2 * field) @ waves.conj().T / len(t)
dz = -(kappa + extra)*z - 1j*(h @ z + disp*z) + .3j*g + pump
res = np.vdot(z, dz + kappa*z).real - np.vdot(z, pump - extra*z).real
assert abs(res) < 1e-11
print("multimode total-energy balance < 1e-11")

# Linearization at zero with zero drive. Compare the integrated Gramian
# obtained from a Lyapunov identity and direct Gauss-Legendre quadrature.
a = -1j*h - np.diag(kappa+extra[:,0])
s = np.diag((np.arange(n) < width).astype(float))
ev, u = np.linalg.eig(a)
u_inv = np.linalg.inv(u)
def prop(time):
    return (u*np.exp(ev*time)) @ u_inv
T = 4.
g0 = np.zeros_like(a)
for x, wt in zip(*np.polynomial.legendre.leggauss(90)):
    v = prop((1+x)*T/2)
    g0 += wt*T/2 * v.conj().T @ s @ v
v = prop(T)
err = a.conj().T @ g0 + g0 @ a - (v.conj().T @ s @ v-s)
assert np.linalg.norm(err) < 1e-10
lo = np.linalg.eigvalsh(g0)[0]
assert lo > 1e-8
print("window", T, "minimum Gramian eigenvalue %.7g" % lo)
