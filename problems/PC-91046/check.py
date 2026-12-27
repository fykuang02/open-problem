"""Verify the extra-orbital perturbation in two constant-density shells."""
import numpy as np

x = 2*np.pi*np.arange(384)/384
k = np.fft.fftfreq(len(x), d=1/len(x))
f = .23+.7*np.cos(x+.2)+.45*np.sin(2*x+.3)+.3*np.cos(3*x+.7)


def test(n):
    m = 1 if n == 2 else 3
    a = np.zeros((m, m))
    a[0, 0] = 1.
    v = np.column_stack((np.ones_like(x), np.sqrt(n-1)*np.cos(x),
                         np.sqrt(n-1)*np.sin(x)))/np.sqrt(n)
    scale = n/len(x)

    def energy(z):
        deriv = np.fft.ifft(1j*k[:, None]*np.fft.fft(z, axis=0), axis=0)
        return scale*np.sum(abs(deriv)**2)

    y = v[:, :m]
    c = scale*y.T@f
    r = scale*(y*f[:, None]).T@(y*f[:, None])
    target = r-np.outer(c, c)
    loss = np.eye(m)*.04 if m == 1 else np.diag(
        [.04, .06, np.trace(target)-.10])
    assert np.min(np.linalg.eigvalsh(loss)) > 0
    tangents, derivatives = [], []
    for i in range(m):
        for j in range(i+1):
            z = np.zeros_like(v)
            z[:, i] += y[:, j]
            z[:, j] += y[:, i]
            z -= (z*v).sum(axis=1)[:, None]*v
            tangents.append(z)
            s = scale*y.T@z[:, :m]
            derivatives.append((s+s.T).ravel())
    mat = np.array(derivatives).T
    coeff, _, rank, _ = np.linalg.lstsq(mat, (target-loss).ravel(), rcond=1e-11)
    w = np.einsum('i,ijk->jk', coeff, tangents)
    assert rank == (1 if n == 2 else 5)
    assert np.linalg.norm(mat@coeff-(target-loss).ravel()) < 1e-10
    slope = energy(f[:, None])-scale*(f@f)+c@a@c+np.trace(a@loss)
    print(f'N={n}, tangent rank={rank}, predicted slope={slope:.6f}')
    for t in (1e-4, 1e-6):
        z = v+t*w
        z *= np.sqrt((1-t*f*f)/(z*z).sum(axis=1))[:, None]
        z = np.column_stack((z, np.sqrt(t)*f))
        assert np.max(abs((z*z).sum(axis=1)-1)) < 1e-13
        b = np.eye(z.shape[1])-scale*z.T@z
        assert np.min(np.linalg.eigvalsh(b)) > 0
        schur = b[:m, :m]-b[:m, m:]@np.linalg.solve(b[m:, m:], b[m:, :m])
        err = np.linalg.norm(schur/t-loss)
        val = (energy(z)-energy(v))/t
        assert err < 10*t and abs(val-slope) < 10*t
        print(f't={t:.0e}, scaled Schur error < {10*t:.0e}, slope={val:.6f}')


for particles in (2, 3):
    test(particles)
