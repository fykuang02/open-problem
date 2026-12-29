"""Finite ferromagnets. Enumerate every even product, endpoint and triple."""
from itertools import combinations, product
from math import exp, fsum, tanh, log, prod, isclose


def check(n, alpha, rho, field):
    mesh, b = 0.28, 0.5
    lam = exp(alpha)*b*rho**(-alpha)
    spins = list(product((-1, 1), repeat=n))
    pairs = list(combinations(range(n),2))
    sets = [s for m in range(2,n+1,2) for s in combinations(range(n),m)]
    ss = {a:[prod(x[i] for i in a) for x in spins] for a in sets}
    def sample(f,log_shift):
        k = -log(tanh(lam*exp(log_shift)*mesh))/2
        J = {(i,j): k*(j==i+1)+alpha/2*((j-i)*mesh>=rho)/(j-i)**2 for i,j in pairs}
        w = [exp(f*mesh*sum(x)+sum(j*ss[a][t] for a,j in J.items()))
             for t,x in enumerate(spins)]
        return log(fsum(w)),[q/fsum(w) for q in w]
    def g(probs,a):
        return fsum(x*y for x,y in zip(probs,ss[a]))
    def pressure(shift):
        return (sample(field,shift)[0]-sample(0.,shift)[0])/(n*mesh)
    p0,pf = sample(0.,0.)[1],sample(field,0.)[1]
    dif = {a:g(pf,a)-g(p0,a) for a in sets}
    err = 2.e-12
    for a in sets:
        assert -err<=dif[a]<=sum(dif[z] for z in combinations(a,2))+err
    def pair(i,j):
        return tuple(sorted([i,j]))
    for i,j in pairs:
        for z in range(n):
            if z in (i,j):
                continue
            assert g(p0,pair(i,z))*dif[i,j]<=dif[pair(i,z)]+dif[pair(z,j)]+err
    # On a mesh the derivative is weighted by dK/d log b.
    y = lam*mesh
    dk = -2*y/(exp(2*y)-exp(-2*y))
    derivative = dk*sum(dif[i,i+1] for i in range(n-1))/(n*mesh)
    h = 1.e-5
    assert derivative <= err
    assert isclose((pressure(h)-pressure(-h))/(2*h),derivative,abs_tol=2.e-9)
    assert isclose(exp(alpha)*b*(rho/2)**(-alpha),
                   2*exp(alpha)*b*2**(alpha-1)*rho**(-alpha))
    return len(sets)


if __name__ == "__main__":
    for n in (5,8,10):
        counts = [check(n,a,r,f) for a,r,f in product((.23,.86),(.25,.7),(.035,1.4))]
        print("sites",n,"even products",sum(counts),"C2, ghost bound, log-rate derivative and dilation: passed")
