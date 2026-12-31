from itertools import combinations, product
from math import exp, sinh
edges = list(combinations(range(4),2))
def cov(k):
    return (abs(k+1)**1.5+abs(k-1)**1.5-2*abs(k)**1.5)/2
for b in (2,3,8):
    for x in range(9):
        value = sum(cov(b*x+i-j) for i,j in product(range(b),repeat=2))/b**2
        assert abs(value*b**.5-cov(x))<1e-11
print('d=1, alpha=1/2 cell subdivision passed')
# Coefficient of the degree-three term in the connected sine cumulant.
coefs = []
for T in combinations(edges,3):
    seen={0}
    for _ in range(3):
        for i,j in T:
            if i in seen or j in seen:
                seen.update((i,j))
    if len(seen)<4:
        continue
    coeff = 0
    for s in product([-1,1],repeat=4):
        term=s[0]*s[1]*s[2]*s[3]
        for i,j in T:
            term *= -s[i]*s[j]
        coeff += term
    coefs.append(coeff)
assert coefs.count(0)==12 and coefs.count(-16)==4
print('labeled trees',len(coefs),'negative star terms',coefs.count(-16))
# G_i equicorrelated with covariance z off the diagonal.
for z in (0.1,0.05,0.01):
    moment=sum(s[0]*s[1]*s[2]*s[3]*exp(-z*sum(s[i]*s[j] for i,j in edges))
               for s in product([-1,1],repeat=4))/16
    value=(moment-3*sinh(z)**2)/z**3
    # Expansion starts at -4 z^3 + 6 z^4 in the equicorrelated case.
    assert abs(value+4-6*z)<9*z*z
    print(z,'scaled fourth coefficient',round(value,7))

# Total cumulance at one site for a binary spin of conditional mean sin(G).
# E sin(G)^2 = v. E sin(G)^4 = h. The unconditional cumulant is -2.
v = (1-exp(-2))/2
h = (3-4*exp(-2)+exp(-8))/8
terms = [
    -2+8*v-6*h,           # E P4
    4*(-2*v+2*h),         # 3+1
    3*(h-v*v),            # 2+2
    6*(v*v-h),            # 2+1+1
    h-3*v*v,              # all singleton
]
assert abs(sum(terms)+2)<1e-13
print('binary coincident fourth cumulant', round(sum(terms), 12))
