"""Check the half-line scattering equation in bands.md by direct summation."""
from math import ceil, exp, fsum, pi, sin, cos, tan, tanh


def check(kappa, k):
    limit = max(100, ceil(28/kappa))
    # Exponential forms avoid positive-argument overflow at long distance.
    def Wminus(r):
        z = exp(-2*kappa*r)
        return 2*z/(1-z)

    def h(r):
        return (exp(-kappa*(r-1)) *
                (1-exp(-2*kappa))/(1-exp(-2*kappa*r)))**2

    lengths = range(1, limit+1)
    a = 1/tan(k/2) + 2*fsum(Wminus(r)*sin(r*k) for r in lengths)
    energy = 2*fsum(h(r)*(1-cos(r*k)) for r in lengths)

    def psi(r):
        return sin(r*k)/tanh(kappa*r) + a*cos(r*k) if r else 0.0

    def discrepancy(r):
        value = fsum(h(l)*(2*psi(r)-psi(r-l)-psi(r+l)) for l in lengths)
        return abs(value - h(r)*psi(r) - energy*psi(r))

    return max(discrepancy(r) for r in (1, 2, 3, 4, 10, 19, 31, 50))


if __name__ == "__main__":
    for kappa in (0.05, 0.125, 0.4, 1., 4., 12.):
        error = max(check(kappa, k) for k in (0.12, 0.37, pi/4, 1.6, 2.9))
        print(f"kappa={kappa:6.3f}  max |residual|={error:.3e}")
        assert error < 2e-11
    print("Scattering residual checks passed. These are finite sums only.")
