"""Independent Jacobi-dn test of the splitting and action integrals."""
import numpy as np
from scipy.special import ellipj, ellipk
from scipy.integrate import quad

phi = np.pi/4
def integral(f):
    return quad(f,-36,36,epsabs=1.e-12,epsrel=1.e-12,limit=400)[0]

for m in [.18, .09, .045]:
    scale = 1 / np.sqrt(2-m)
    amp = np.sqrt(2)*scale
    freq = np.pi * scale / ellipk(m)
    def p(t, phase):
        sn, cn, _, _ = ellipj(scale*(t+phase/freq),m)
        return -amp * scale * m * sn * cn
    def q(t):
        return np.sqrt(2)/np.cosh(t)
    def J(tau):
        return -integral(lambda t: q(t+tau)*(p(t,phi)+p(t,-phi)))
    beta = 1.e-4
    dj = (J(beta)-J(-beta))/(2*beta)
    direct = integral(lambda t: q(t)*np.tanh(t)*(p(t,phi)+p(t,-phi)))
    kicks = [2*integral(lambda t: q(t)*p(t,phase))/freq for phase in [phi,-phi]]
    assert abs(J(0))<1.e-10 and abs(dj-direct)<1.e-8
    assert dj<0 and kicks[0]<0 and abs(sum(kicks))<1.e-9
    print(f"m={m:.3f}, dJ={dj:.7f}, action coefficients={kicks[0]:.7f}, {kicks[1]:.7f}")
# Test the invariant four-site reduction on a periodic lattice.
a, b, c = .2, -.7, .9
x = np.tile([a,b,c,b],5)
force = np.roll(x,-1)+np.roll(x,1)-2*x
assert np.allclose(force,np.tile([2*(b-a),a+c-2*b,2*(b-c),a+c-2*b],5))
print("20-site reduction passed")
