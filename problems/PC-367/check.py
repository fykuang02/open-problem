"""Exact-sector combinatorics for an atomic attraction, not AFMC data."""
from math import cosh, exp, fsum, lgamma, log, sinh

def sector(V,u,d,beta,penalty=0.0):
    # Attractive U=1. Group by double occupancy.
    terms=[]
    for k in range(max(0,u+d-V),min(u,d)+1):
        counts=(k,u-k,d-k,V-u-d+k)
        energy=-k+penalty*((u+d)%2)
        logweight=-sum(lgamma(n+1) for n in counts)-beta*energy
        terms.append((energy,logweight))
    # Omitted log(V!) cancels in staggering.
    h=max(y for e,y in terms)
    Z=fsum(exp(y-h) for e,y in terms)
    return (fsum(e*exp(y-h) for e,y in terms)/Z,-(log(Z)+h)/beta)

def pair(V,beta,penalty=0.0):
    m=V//2
    assert 2*m+1==V
    sectors=[sector(V,u,d,beta,penalty) for u,d in
             ((m+1,m),(m,m),(m+1,m+1))]
    return tuple(x-(y+z)/2 for x,y,z in zip(*sectors))

for beta in (.7,1.5,2.7):
    pred=(cosh(beta/2)/2,sinh(beta/2)/beta)
    prev=(1e9,1e9)
    print("beta",beta,"asymptotic V*dE, V*dF",*map(lambda x:round(x,7),pred))
    for V in (31,125,501,2001):
        observed=pair(V,beta)
        parity=pair(V,beta,.125)
        assert all(abs(x-y-.125)<1e-7 for x,y in zip(parity,observed))
        err=tuple(abs(V*x-y) for x,y in zip(observed,pred))
        assert all(x<y for x,y in zip(err,prev))
        assert observed[1]>0
        prev=err
        print(V,"%.7f %.7f"%(V*observed[0],V*observed[1]))
    assert max(prev)<.002
