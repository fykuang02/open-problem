"""Deterministic instantaneous tests on finite Fourier polynomials."""
import numpy as np

N = 2048
theta = np.arange(N)*(2*np.pi/N)


def test(L, amplitude):
    u = amplitude*(np.sin(L*theta+.31)+.3*np.cos((L+2)*theta)
                   +.13*np.cos(2*L*theta-.4))

    def op(w, order=0, r=0.):
        k = np.fft.fftfreq(N, 1/N)/L
        F = np.fft.fft(w)
        # Keep analytical support, including every quadratic product.
        F[np.abs(k) > 2*max(L+2, 2*L)/L + 1e-8] = 0
        return np.fft.ifft(F*(1j*k)**order*np.exp(-.5*(r*k)**2)).real

    ux = op(u,1)
    ut = -u*ux-op(u,2)-op(u,4)
    D, E = np.mean(ux**2), np.mean(op(u,2)**2)
    for r in (.125,.25,.5):
        U,p,q = (op(u,k,r) for k in range(3))
        v,w = op(ut,0,r), op(ut,1,r)
        F_x = op(u*ux,1,r)-p*p-U*q
        np.testing.assert_allclose(w+U*q, -p*p-F_x-op(u,3,r)-op(u,5,r),
                                   atol=1e-9*max(1.,D))

        def fit(a):
            x,y = v+a*p, w+a*q
            c = -(p*x+r*r*q*y)/(p*p+(r*q)**2)
            return np.hypot((x+c*p)/r, y+c*q)

        M = fit(0.)
        np.testing.assert_allclose(M,fit(7.+np.sin(theta)),atol=1e-7)
        np.testing.assert_allclose(M,np.abs(p*w-v*q)/np.hypot(p,r*q),
                                   atol=1e-7)
        Z = (2/r+4/r**3)*E**.5
        a = np.mean(abs(M-ux**2))/(4*r*(D*E)**.5+1.5*r*r*E+Z)
        b = abs(M.mean()-D)/(2*r*(D*E)**.5+2.5*r*r*E+Z)
        assert 0 <= a < 1 and 0 <= b < 1
        print("L=%d A=%d r=%.3f ratios %.6f %.6f" % (L,amplitude,r,a,b))


for pair in [(1,2),(7,100),(41,10000)]:
    test(*pair)
