"""PC-8433 checks of the threshold correction and two-site leakage."""
import numpy as np

rng = np.random.default_rng(8433)
a, b, g = .9, 1., 2.
r = a / b
sites = np.arange(-5, 7)
V = rng.uniform(-3, 3, len(sites))


def rhs(z, A):
    return -1j * (a * np.r_[z[1:], 0] + b * np.r_[0, z[:-1]]
                  + (V + g * A * abs(z)**2) * z)


def correction(z, A, d):
    y = abs(z)**2
    u, v = y[:-1], y[1:]
    D = np.empty_like(u)
    equal = abs(u - v) < 1e-12
    D[equal] = 12 * np.maximum(u[equal] - d, 0)**2
    k = ~equal
    D[k] = 4 * (np.maximum(u[k]-d, 0)**3 - np.maximum(v[k]-d, 0)**3) / (u[k]-v[k])
    X = np.real(z[:-1].conj() * z[1:])
    return (r**sites @ np.maximum(y-d, 0)**4
            + 2*a/(g*A) * (r**sites[:-1] @ (X*D)))


# The derivative of F along the vector field is exactly proportional
# to 1/A when z is held fixed and A varies.
for _ in range(16):
    z = rng.uniform(0, 1, len(sites)) * np.exp(1j*rng.uniform(0, 6, len(sites)))
    for d in [.25, .5]:
        slopes = []
        for A in (1., 4., 16.):
            h = 1.e-6 / A
            dz = rhs(z, A)
            slopes.append(A * (correction(z+h*dz, A, d) - correction(z-h*dz, A, d))/(2*h))
        assert np.ptp(slopes) < 4.e-6
print("Threshold correction scaling: 32 checks")

for A in (1., 5., 50., 500.):
    for phase in np.linspace(0, 2*np.pi, 33):
        z = np.zeros(len(sites), complex)
        z[5:7] = np.array([1, np.exp(1j*phase)]) / np.sqrt(2)
        dz = rhs(z, A)
        speed = (sites - .5) @ (2 * np.real(z.conj()*dz))
        coeff = (sites * (sites-1)) @ abs(dz)**2 - speed**2
        predicted = a*a + b*b - ((a+b)*np.sin(phase)/2)**2
        assert abs(coeff-predicted) < 1.e-10
print("Half-integer second-order coefficient: 132 checks")
print("Minimum coefficient:", round(a*a+b*b-(a+b)**2/4, 7))
