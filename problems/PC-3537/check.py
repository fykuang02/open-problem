"""Finite algebra, decoration marginalization and contour majorants."""
from math import cosh, exp, log, tanh, isclose
from itertools import product

def g(x, y):
    return -1 if x == y == -1 else 1


def test():
    signs = [-1, 1]
    for x, y, e, f in product(signs, repeat=4):
        assert g(x,y)*g(e*x,f*y)*g(-x,y)*g(-e*x,f*y) == f
    print('single-flip parity: all 16 cases')
    t = 16*exp(-10.4)
    branching = 2*t/(1-t)**2
    around = 4*t*(1+t)/(1-t)**3 + 16*t/(1-t)**2 + 16*t/(1-t)
    print('ancestor and surrounding bounds %.9f %.9f' % (branching, around))
    assert branching < .002 and around < .02
    beta = 2.1
    A, B, J = .35, .25, 3.1
    shift = log(cosh(beta*(A+B))/cosh(beta*(A-B)))/(2*beta)
    norm = 2*(cosh(beta*(A+B))*cosh(beta*(A-B)))**.5
    for x, y in product(signs, repeat=2):
        z = sum(exp(beta*(J*x*y+b*(A*x-B*y))) for b in signs)
        assert isclose(z, norm*exp(beta*(J-shift)*x*y), rel_tol=1.e-12)
    print('horizontal shift %.9f' % shift)
    weights = [1.15, 1.52, 1.01, 1.73]
    count = 0
    for bond in product(signs, repeat=4):
        mass = 0.
        for u in product(signs, repeat=5):
            direct = .5
            recursive = .5
            for k, c in enumerate(weights):
                s = bond[k]*u[k]*u[k+1]
                direct *= exp(beta*c*s)/(2*cosh(beta*c))
                recursive *= (1+s*tanh(beta*c))/2
            assert isclose(direct, recursive, rel_tol=1.e-11)
            mass += direct
            count += 1
        assert abs(mass-1) < 1.e-12
    print('conditional row weights checked', count)


if __name__ == '__main__':
    test()
