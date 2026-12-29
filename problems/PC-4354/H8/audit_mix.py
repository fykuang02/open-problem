"""Independent FFT and ordered-triple check. Pass the NeuralHubbard checkout root."""
from hashlib import sha256
from itertools import product
from pathlib import Path
import sys
import numpy as np

HASH = {
    16: "33378480512aeb99b25ba07c741527da1a9b94aa6b0aa8c003d0696021515256",
    32: "e31acc6b18d51cc64df53693f75644b5174be058bd68a25edac7474e3ffc2d41",
}


def check(root, L):
    f = root / "weights" / f"tp0_L{L}_nngpeps_spins.npz"
    if sha256(f.read_bytes()).hexdigest() != HASH[L]:
        raise ValueError(f)
    with np.load(f, allow_pickle=False) as a:
        bits = np.unpackbits(a["bits"], axis=-1).reshape(8192, 2, L, L)
    np.testing.assert_equal(bits.sum((2, 3)), 7*L**2//16)
    up, dn = bits.astype(np.int16).transpose(1, 0, 2, 3)
    # NumPy ifft has positive phase and divides by L. Keep one mode along x.
    z = np.fft.ifft((up-dn)*0.5, axis=1)[:, 7*L//16, :].copy()
    z[:, 1::2] *= -1
    c = np.fft.ifft(up+dn-7/8, axis=1)[:, 7*L//8, :].copy()
    Z, C = z.mean(axis=1), c.mean(axis=1)
    u = (C.conj()*Z**2).real
    B = u.mean()
    R = B**2 / ((abs(C)**2).mean()*(abs(Z)**4).mean())
    # A real coefficient, no intercept. Check the actual residual on the archive.
    A = np.concatenate(((Z**2).real, (Z**2).imag))[:, None]
    y = np.concatenate((C.real, C.imag))
    alpha = np.linalg.lstsq(A, y, rcond=None)[0]
    np.testing.assert_allclose(R, 1-np.sum((y-A@alpha)**2)/np.sum(y**2), atol=2e-14, rtol=0)
    power = np.sum(abs(C[u>0])**2)/np.sum(abs(C)**2)
    # Explicit distance test on all ordered triples, including both spin orders.
    def dist(i, j):
        return min(abs(i-j), L-abs(i-j))
    D = np.mean([(c[:, i].conj()*z[:, j]*z[:, k]).real.mean()
                 for i, j, k in product(range(L), repeat=3)
                 if min(dist(i, j), dist(j, k), dist(k, i)) >= L//4])
    print(f"{L=} {B=:.15g} {D=:.15g} {R=:.15g} alpha={alpha[0]:.12g} "
          f"fraction_positive={(u>0).mean():.10g} power_positive={power:.10g}")
    return B, D, R


if __name__ == "__main__":
    for size in HASH:
        check(Path(sys.argv[1]), size)
