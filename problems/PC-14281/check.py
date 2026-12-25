"""Rational checks of covariance identities. No late-time extrapolation."""
from fractions import Fraction as Q

def mean(xs):
    return sum(xs,Q())/len(xs)

def cov(a,b):
    return mean([x*y for x,y in zip(a,b)])-mean(a)*mean(b)

def test_separation():
    # Two position snapshots, with exactly four rods in each.
    samples = [[Q(x,10) for x in s] for s in [(-4,-1,1,4),(-4,-2,1,3)]]
    n = 4
    centers = [mean(s) for s in samples]
    def avg(s,t):
        return mean([(a-b)**2 for a in s for b in t])
    lhs = n*(mean([avg(s,s) for s in samples]) -
             mean([avg(s,t) for s in samples for t in samples]))
    assert lhs == -2*n*cov(centers,centers)
    print("weighted signed covariance in finite example",lhs)

def multiply(a,b):
    c = [Q()]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            c[i+j] += u*v
    return c

def gaussian(c,variance):
    # Polynomial expectation under a common centered Gaussian translation.
    moment = Q(1)
    ans = c[0]
    for j in range(2,len(c),2):
        moment *= variance*(j-1)
        ans += c[j]*moment
    return ans

def test_translation(kinetic):
    # Polynomial tests f=g=x^2 check covariance algebra only.
    # Coefficients are ordered by power in the common translation.
    states = [((-4,-1,1,4),(-2,1,-1,2)),((-4,-2,1,3),(1,0,-1,1))]
    polys=[]
    for xs,vs in states:
        x=[Q(y,10) for y in xs]
        w=[Q(v*v,2) if kinetic else Q(1) for v in vs]
        polys.append([mean([u*a*a for a,u in zip(x,w)]),
                      mean([2*u*a for a,u in zip(x,w)]),mean(w)])
    a,b,c=zip(*polys)
    leading=mean([q*q for q in b])+2*cov(a,c)
    next_term=3*mean([q*q for q in c])-mean(c)**2
    for n in (4,40,400):
        d2 = Q(1,500)
        v = d2/n
        e2 = mean([gaussian(multiply(poly,poly),v) for poly in polys])
        e = mean([gaussian(poly,v) for poly in polys])
        assert n*(e2-e**2-cov(a,a)) == d2*leading+d2**2*next_term/n
    print("common translation coefficient", "kinetic" if kinetic else "density",leading)

test_separation()
test_translation(False)
test_translation(True)
d0=Q(1,2)**2/12
d1=(1+Q(1,10))/50
assert d1-d0 == Q(7,6000)
print("limiting center variances scaled by N",d0,d1,"difference",d1-d0)
print("two-preparation lower bound",Q(1,10)/(32*50))
