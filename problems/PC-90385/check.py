"""Exact integration of model troughs and the split ramp. No profile solve."""
import math

alpha = .98
c = (1 + alpha)/2
d = c*(2-c)
beta = 2/d

def psi(s):
    assert 1-c < s < c
    # Integrate 2u/d on [s,1] and 2u/c^2 on [s,c].
    def prim(r):
        return (2*r**3 - 3*s*r*r + s**3)/3
    return prim(1)/d + prim(c)/(c*c)

lo,hi = .1,.7
for _ in range(60):
    mid = (lo+hi)/2
    if psi(mid) > 1-mid:
        lo = mid
    else:
        hi = mid
theta = (hi+lo)/2
n = (1-theta**2)/d + 1 - theta**2/c**2
tau,lam = 1.,1/theta   # choose speed units
a0 = n-1
p = beta-1+2*n/(n-1)
M = 1.5
bc = M*(n-1)

def troughs(m,b):
    X = m - M*math.log(m)+1
    ans = 0.
    for k in range(math.floor(X),m+6):
        z = k-X
        # Work in coordinates relative to k to retain narrow widths.
        start = max(-z,0.)
        end = min(.25*k**(-b), M*math.log(k)-z)
        if end>start:
            ans += math.exp(a0*(z+start))*math.expm1(a0*(end-start))/a0
    return ans

def residual(m):
    X = m - M*math.log(m)+1
    C = X-(p-beta+1)*math.log(X)+2*math.log(X)+math.log(X)/4
    J = (lam-1)*X + (lam+a0)*(m-X) + (p-beta+1)*math.log(X)-math.log(X)/4
    # O(log^2 X/X) after adding back the cost of log L with L=X^(1/4)
    return lam*m*psi(C/(lam*m)) - J + (n-1)*math.log(X)/4

print('theta, n, critical width power: %.9f %.9f %.9f'%(theta,n,bc))
print('m        b=bc-.35    b=bc     b=bc+.35     split remainder')
for m in (1000,10000,100000,1000000):
    a,b,r = (troughs(m,w) for w in (bc-.35,bc,bc+.35))
    print('%7d %11.6g %10.6g %11.6g %14.6g'%(m,a,b,r,residual(m)))
assert a>50*b and r<b/50 and abs(residual(m))<.002
