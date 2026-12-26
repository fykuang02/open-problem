"""Additional algebra and exact finite examples. Requires SymPy 1.14.
No imports from the two primary verifiers. Run with python -I -B -OO.
"""
from itertools import product, combinations
from math import prod
import sympy as sp


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def zero(value, label):
    require(sp.cancel(value) == 0, label)


def algebra():
    g, l, k, q, u, r, v, f = sp.symbols("g l k q u r v f")
    D = 1 - u*g
    a1 = (1+u)*(1-u*q)*r
    a2 = D*(v-u*f)+u*(l-u*k)*r
    a3 = D*(f-u*v)+u*(k-u*l)*r
    F = 2+2*q-2*g+k-2*l+u*(2*q-4*g+2*k-l)
    zero(2*a1+2*a2-a3 - D*(1+2*u)*(2*(r+v)-f)+u*F*r+3*u*D*v,
         "asymmetric distance gap")
    zero(F.subs({l:g, q:g, k:g**2})-(1-u)*D
         - (1-g)**2-u*(2*g**2-2*g+1-u*g), "diagonal minimum")
    t, gp, gpp, h, B, x = sp.symbols("t gp gpp h B x", positive=True)
    G, T = g+x*gp+x**2*gpp/2, t-x*h+x**2*B/2
    y = G*sp.log(T)
    L = -sp.log(t)
    value = (y.diff(x)**2+y.diff(x, 2)).subs(x, 0)
    zero(value - (g*(g-1)*(h/t)**2 + g*B/t + 2*(g*L-1)*gp*h/t
                  + L**2*gp**2-L*gpp), "affine Hessian")
    b, z = sp.symbols("b z", positive=True)
    # Derivative of the antiderivative used to recover the width from the beta law.
    zero(sp.diff((z/(1-z))**b/b, z)/(z/(1-z))**b - 1/(z*(1-z)),
         "beta primitive")
    print("PASS symbolic distance gap, minimum, reciprocal Hessian and beta primitive")


def direct_derivatives():
    # Independent variable x multiplies one aligned weight exp(2K).
    # Full enumeration and adjugates, without a Walsh transform or LDL tests.
    x = sp.Symbol('x')
    count = minors = 0
    pairs = list(combinations(range(4), 2))
    for fields in ((1, 1, 1, 1), (2, 1, 3, 4)):
        for i, j in pairs:
            total = 0
            first, second = sp.zeros(4, 1), sp.zeros(4)
            for spins in product([-1, 1], repeat=4):
                prob = prod(a for a, s in zip(fields, spins) if s > 0)
                prob *= prod(w for (a,b), w in zip(pairs, (2,1,3,4,1,2))
                             if spins[a] == spins[b])
                if spins[i] == spins[j]:
                    prob *= x
                col = sp.Matrix(spins)
                total += prob
                first += prob*col
                second += prob*col*col.T
            G = sp.cancel((second[i,j]/total).subs(x, 1))
            numerator = total * second - first*first.T
            # Differentiate the inverse itself before specializing x to 1.
            inverse = numerator.adjugate() * total**2
            det = numerator.det()
            precision = inverse.applyfunc(lambda v: sp.cancel(v/det))
            derivative = 2*precision.diff(x).subs(x, 1)
            gap = derivative.copy()
            for a in (i,j):
                gap[a,a] -= 2*G/(1-G**2)
            gap[i,j] += (1+G**2)/(1-G**2)
            gap[j,i] += (1+G**2)/(1-G**2)
            require(gap == gap.T, "asymmetric gap")
            for size in range(1,5):
                for idx in combinations(range(4), size):
                    require(gap.extract(idx, idx).det() >= 0, "negative minor")
                    minors += 1
            count += 1
    print(f"PASS {count} direct inverse derivatives and {minors} principal minors")


def transforms():
    # Differentiate the unnormalized integrals for a general finite atomic example.
    x = sp.Symbol("x", positive=True)
    rows = ((1,5),(2,1),(5,9),(8,3),(13,1))
    for p in (2, 3, 8):
        weights = [a*s**p/(s**p+x**p) for s,a in rows]
        W = sum(weights)
        scores = [x**p/(s**p+x**p) for s,a in rows]
        mean = sum(w*z for w,z in zip(weights, scores))/W
        moment = sum(w*z**2 for w,z in zip(weights, scores))/W
        for M in (1, 2, 3, 7, 11):
            zero((x*W.diff(x)/W+p*mean).subs(x, M), "signed derivative")
            zero((x*mean.diff(x)-p*(mean-2*moment+mean**2)).subs(x, M),
                 "variance identity")
    # Endpoint checks for two elementary integrals in the thermal application.
    require(sp.integrate(x**(-sp.Rational(5,4)), (x, 1, sp.oo)) == 4,
            "integrable scale")
    print("PASS 30 atomic derivative identities and the thermal integral")


if __name__ == "__main__":
    algebra()
    direct_derivatives()
    transforms()
