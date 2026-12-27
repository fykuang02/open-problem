"""Check the cavity algebra on a discrete analogue and the dimension exponents."""
from fractions import Fraction as F
from itertools import product
from math import exp, log, prod

# A seven-cycle. Equal sites conflict as well. Activities in the marked
# region are multiplied by t.
n=7
R=set(range(4))
states=[v for v in product((0,1),repeat=n)
        if all(v[i]+v[i-1]<=1 for i in range(n))]


def blocked(i,j):
    return (i-j)%n in (0,1,n-1)


def trial(t):
    def z(i):
        return F(1,5)*(t if i in R else 1)
    data=[]
    for v in states:
        p=prod(z(i) for i in range(n) if v[i])
        avail={i for i in R if not any(v[j] and blocked(i,j) for j in range(n))}
        count=sum(v[i] for i in R)
        birth=sum(z(i) for i in avail)
        overlap=sum(z(i)*z(j) for i in avail for j in avail if blocked(i,j))
        data.append((p,count,birth,overlap))
    Z=sum(a[0] for a in data)
    def E(f):
        return sum(p*f(k,a,o) for p,k,a,o in data)/Z
    mu=E(lambda k,a,o:k)
    var=E(lambda k,a,o:(k-mu)**2)
    T=E(lambda k,a,o:o)
    assert E(lambda k,a,o:a)==mu
    assert E(lambda k,a,o:k*a)==E(lambda k,a,o:k*(k-1))
    assert E(lambda k,a,o:(k-a)**2)==mu+T
    assert var*(mu+T)>=mu**2
    assert var>=mu-T
    return Z,mu,T


vals=[trial(F(j,64)) for j in range(65)]
print("65 exact marked-activity tests on",len(states),"independent sets")
print("void cost %.8f, mean %.8f, triangle %.8f" %
      (log(float(vals[-1][0]/vals[0][0])),float(vals[-1][1]),float(vals[-1][2])))
a=(1-log(2))/2
near=log(2)
far=min(-log(.9),-.5*log(1-.9**2/4))
print("activity exponent %.10f; two margins %.10f %.10f"%(a,near-2*a,far-a/2))
assert near-2*a>.38 and far-a/2>.028
# Numerical check of one finite-dimensional version of the triangle
# prefactor, supplying a hypothetical lower gap gamma, not computing it.
for d in (256,512,1024,2048):
    gamma=.999
    rho=a*d/gamma
    eps=3*(15/16)**(d/2)
    log_near=log(3)+2+2*rho-d*log(2)
    # Bound separately by the empty-ball denominator on t<=1/2
    # and by Jensen at t>=1/2 (convex exponent, check both ends).
    coeff=max(0,3-gamma*(2.5-eps),2+log(2)-gamma*(2.5-eps),
              2-gamma*(2-eps))
    log_far_upper=log(2)+3+coeff*rho-d*far
    print("d",d,"log(T/(t*rho)^2) upper if gamma >= .999: %.6f"%
          (log(2)+max(log_near,log_far_upper)))
