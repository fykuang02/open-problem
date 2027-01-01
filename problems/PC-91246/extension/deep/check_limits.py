"""Finite checks of the two endpoint analyses. Run from this folder with mpmath."""
import importlib.util
from pathlib import Path
import mpmath as m

src = Path(__file__).with_name('check.py')
spec = importlib.util.spec_from_file_location('spatial_modes', src)
modes_file = importlib.util.module_from_spec(spec)
spec.loader.exec_module(modes_file)
modes = modes_file.modes

def D(a, H, w):
    return w * m.diff(lambda s: modes(a, H, s)[0], w) / modes(a, H, w)[0]

def R(t, rho):
    p = modes_file.roots(t)[2]
    return p**2 * (m.exp(rho)/(p-1)**2 + m.exp(-rho)/(p+1)**2) / 2 - 2/(p**2-1)

def test():
    m.mp.dps = 110
    H = m.mpf(10)**7
    print('Crossover at H=10^7: t, rho, relative discrepancy of R')
    for t, rho in [(m.mpf('.2'), m.mpf('.7')), (m.mpf('2'), m.mpf('1.4'))]:
        a = t * rho / H
        J = modes(a,H,H/t)[0]
        actual = H**2/(2*J) - (1-2*a)*H
        err = abs(actual/R(t,rho)-1)
        print(*[m.nstr(x, 10) for x in (t,rho,err)])
        assert err < m.mpf('1e-5')
    print('Small aH, H=10^7: aH, af*/H from a local derivative root')
    for mu in map(m.mpf,['1e-4','1e-8','1e-12']):
        a = mu / H
        G = lambda z: D(a,H,m.sqrt(z*H/a))
        assert G(m.mpf('.58')) > 0 and G(m.mpf('.68')) < 0
        root = m.findroot(G,(m.mpf('.58'),m.mpf('.68')),tol=m.mpf('1e-65'))
        print(m.nstr(mu,5),m.nstr(root,14))
    assert abs(root-m.mpf(5)/8)<m.mpf('1e-5')
    print('Nearly symmetric d=10^-30: H, w, d(log J)/d(log w)')
    d=m.mpf('1e-30')
    for H,w in [(100000,80),(100,100),(100,100000000)]:
        g=D((1-d)/2,m.mpf(H),m.mpf(w))
        print(H,w,m.nstr(g,13))
        assert g<0
    print('All finite checks passed.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    test()
