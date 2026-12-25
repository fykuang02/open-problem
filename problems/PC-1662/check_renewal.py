"""Finite checks of the renewal and lagged envelopes. Standard library only."""
from math import exp, fsum, isclose

def half_gamma_overlap(x, a, c, k, l):
    # Density at x>=0 for Gamma(k,a)-Gamma(l,c), from a
    # binomial expansion of the first gamma density in the overlap.
    # l=0 denotes an atom at the origin.
    if l == 0:
        assert k == 1
        return exp(-x/a)/a
    # The j=k-1 term in the expansion, then step down by recurrence.
    # It integrates y^(k+l-2) exp[-y(a^-1+c^-1)].
    r = 1/a+1/c
    from math import comb
    term = comb(k+l-2,l-1)*(c/(a+c))**(k-1)*(a/(a+c))**(l-1)/(a+c)
    terms = [term]
    for j in range(k-1,0,-1):
        term *= j*x*r/((k-j)*(j+l-1))
        terms.append(term)
    return exp(-x/a)*fsum(terms)

def overlap(x,a,c,k,e):
    if x>=0:
        return half_gamma_overlap(x,a,c,k,k-e)
    if k==e:
        return 0.
    return half_gamma_overlap(-x,c,a,k-e,k)

def target(x,a,c,e):
    # Integral of the first exponential against the renewal potential,
    # plus its own density in the lagged case. Use the right limit at 0.
    theta = 1/c-1/a
    same= min(1.,exp(theta*x))/abs(a-c)
    return same*(c/a if e and ((x<0)==(a>c)) else 1.)

count=0
ratios=[]
for ai,cj in [(2.,1.),(1.,2.),(1.75,1.25),(1.25,1.75)]:
    for h in [.125,1.,3.]:
        a,c=ai*h,cj*h
        for d in (-5.,-1.,-.0001,0.,.0001,1.,5.):
            for e in (0,1):
                v=fsum(overlap(d*h,a,c,k,e) for k in range(1,181))
                y=target(d*h,a,c,e)
                assert isclose(y*h,target(d,ai,cj,e),rel_tol=2e-14)
                assert 0<v<=y*(1+2e-13)
                assert v>.91*y
                assert y*h<=1/abs(ai-cj)+e/ai+1e-13
                count+=1
                ratios.append(v/y)
print('Cases checked',count)
print('Minimum fraction of envelope at 180 steps %.7f'%min(ratios))
