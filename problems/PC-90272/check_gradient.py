"""Exact finite identities underlying gradient.md. Standard library only."""
from fractions import Fraction as Q
from itertools import product
from math import prod


def require(ok):
    if not ok:
        raise ArithmeticError("gradient identity failed")


def moments(weights, a, b):
    den = sum(weights.values())

    def e(*ids):
        return sum(q*prod(s[j] for j in ids) for s,q in weights.items()) / den

    def cov(i, j):
        return e(i,j)-e(i)*e(j)

    # Independently differentiate numerator / denominator twice.
    def derivatives(z):
        def d(i):
            return e(i,z)-e(i)*e(z)

        def dd(*ids):
            return -2*e(z)*(e(*ids,z)-e(*ids)*e(z))
        first = e(a,b,z)-e(a,b)*e(z)-e(a)*d(b)-e(b)*d(a)
        second = dd(a,b)-dd(a)*e(b)-dd(b)*e(a)-2*d(a)*d(b)
        return first, second

    return e, cov, derivatives


def finite():
    words = list(product((-1, 1), repeat=4))
    fields = [Q(1,4), Q(-2,7), Q(0), Q(3,5)]
    bonds = [(0,1,Q(1,3)),(1,2,Q(1,7)),(2,3,Q(2,5)),(3,0,Q(1,2))]
    # Individual weights use 1 + spin*tanh(field).
    prior = {s: prod(1+s[i]*z for i,z in enumerate(fields))*
             prod(1+t*s[i]*s[j] for i,j,t in bonds) for s in words}
    Z = sum(prior.values())
    tests = drift = mutation = det = 0
    for a,b in product(range(4), repeat=2):
        e, cov, der = moments(prior, a, b)
        mass = cov(a,b)
        require(mass > 0)
        tilt = {(x,y): prior[x]*prior[y]*(x[a]-y[a])*(x[b]-y[b])/(2*Z**2*mass)
                for x,y in product(words, repeat=2)}
        require(sum(tilt.values()) == 1)
        for z in range(4):
            first, second = der(z)
            require(first/mass == sum(q*(x[z]+y[z]-2*e(z))
                     for (x,y),q in tilt.items()))
            require(second/2 + first*e(z) == -cov(a,z)*cov(z,b))
            require(cov(a,z)*cov(z,b) <= mass*cov(z,z))
            drift += 1
            mutation += second/2 != -cov(a,z)*cov(z,b)
        for vector in [(2,-1,0,1),(1,1,-1,2),(-2,0,2,-1)]:
            # exp(t) = 3/2, offsets cancel in (G2).
            r = {x: Q(3,2)**sum(x[i]*v for i,v in enumerate(vector)) for x in words}
            updated = {x: prior[x]*r[x] for x in words}
            after = moments(updated, a, b)[1](a,b)
            lhs = sum(q*r[x]*r[y] for (x,y),q in tilt.items())
            require(lhs == after/mass * (sum(updated.values())/Z)**2)
            tests += 1
    require(mutation > 0)
    print("replica tilts, derivatives and FKG, missing drift rejected",tests,drift,mutation)

    for n in range(2,9):
        # Unnormalized transfer matrices with bond factor r^(sigma*sigma').
        t = Q(4,3)
        w = {x: prod(t**(a*b) for a,b in zip(x,x[1:]))*
             prod(Q(i+3,i+2)**s for i,s in enumerate(x))
             for x in product((-1,1),repeat=n)}
        e,c,d = moments(w,0,n-1)
        C = c(0,n-1)
        require(C*sum(w.values())**2 == 4*(t**2-t**(-2))**(n-1))
        for i in range(n):
            require(d(i)[0] == -2*C*e(i))
            det += 1
    print("path determinants and gradient entries",7,det)
    print("PASS")


if __name__ == "__main__":
    finite()
