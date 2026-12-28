"""PC-3550. Integer-only enclosure of the filtered trimer contrast, N=24.
No external libraries. See README for the error analysis.
"""
from math import isqrt, comb, factorial
from fractions import Fraction as Q
from itertools import accumulate

N = 24
S = 1 << 80
rate = Q(3, 5)
m = 96
deg = 15
steps = 32*m
states = [(i,j,N-i-j) for i in range(N+1) for j in range(N-i+1)]
D = len(states)
idx = {v:k for k,v in enumerate(states)}
rows = []
r0, r1, s0, s1 = ([] for _ in range(4))
hopping = [[0,20,7],[20,0,14],[7,14,0]]
for k, v in enumerate(states):
    i,j,z = v
    diag = Q(3*sum(u*(u-1) for u in v),N)+Q(3*j-2*z,5)-40
    row = [(k,int(diag*S))]
    for a in range(3):
        for b in range(3):
            if a == b or not v[b]:
                continue
            v2 = list(v)
            v2[a] += 1
            v2[b] -= 1
            h = hopping[a][b]
            H = isqrt(S*S*h*h*v2[a]*v[b]//400)
            row.append((idx[tuple(v2)],-H))
    rows.append(row)
    # Both initial amplitudes have phase i^z up to a real sign.
    p = comb(N,j)*7**j * 3**z if i == 0 else 0
    r = isqrt(p*S*S//10**N)
    factor = 10*j-7*N
    s = isqrt(p*S*S*factor**2//(10**N*21*N))
    if factor < 0:
        s = -s
    sign = 1 if z%4 < 2 else -1
    r0.append(sign*r if z%2==0 else 0)
    r1.append(sign*r if z%2 else 0)
    s0.append(sign*s if z%2==0 else 0)
    s1.append(sign*s if z%2 else 0)

assert D == 325
assert all(dict(rows[i])[j]==h for j,row in enumerate(rows) for i,h in row)
assert max(sum(abs(h)+1 for _,h in row) for row in rows) <= 53*S
R = Q(53,m)
assert R < Q(3,5)
taylor = R**(deg+1)/factorial(deg+1)
err = Q(26,S) + steps*(2*taylor+Q(2000,S))
assert err < Q(1,10**12)
# Bernoulli remainder for the infinite trapezoid, pi>3 and zeta(12)<1.001.
quad = 2*Q(1001,1000)*(Q(4*53+15,6*m))**12
assert quad < Q(3,10**5)
print("D",D,"shift",40,"operator norm upper",53,"scale",S,flush=True)
print("state error < 1e-12, quadrature error < 3e-5")

# Compiling directly from the fixed sparse row data is unnecessary.
# Use a zero column to pad all rows to a common length seven.
rows = [row + [(0,0)]*(7-len(row)) for row in rows]

def mult(x,Den):
    return [(a*x[i]+b*x[j]+c*x[k]+d*x[l]+e*x[p]+f*x[q]+g*x[r])//Den
            for ((i,a),(j,b),(k,c),(l,d),(p,e),(q,f),(r,g)) in rows]


def move(A,B):
    X,Y = A[:],B[:]
    for j in range(1,deg+1):
        A, B = mult(B,j*m*S),mult(A,-j*m*S)
        X = [x+a for x,a in zip(X,A)]
        Y = [y+b for y,b in zip(Y,B)]
    return X,Y


def stats():
    F = X = j = 0
    for d in range(N+1,0,-1):
        p = q = 0
        for k in range(j,j+d):
            a = r0[k]*s0[k]+r1[k]*s1[k]
            b = r0[k]*s1[k]-r1[k]*s0[k]
            p += a
            q += b
            F += a*a+b*b
        X += p*p+q*q
        j += d
    return F, X-F


def floorq(z):
    return z.numerator//z.denominator


# exp(-rate/m), alternating lower and upper rational truncations.
def series(n):
    return sum((-rate/m)**k/factorial(k) for k in range(n+1))

fac_lo = floorq(S*series(11))
fac_hi = floorq(S*series(12))+1
lo = hi = S
Fsum = Dsum = 0
for j in range(steps+1):
    assert 0 <= lo <= hi <= S and hi-lo < 20000
    w = lo*(S-lo)**12
    Fval,Dval = stats()
    Fsum += w*Fval
    Dsum += w*Dval
    if j < steps:
        lo = (lo*fac_lo)//S
        hi = (hi*fac_hi+S-1)//S
        r0,r1 = move(r0,r1)
        s0,s1 = move(s0,s1)
assert Q(13*hi,S) < Q(1,10**7)
unit = 13*rate/(m*S**17)
print("scaled floor values (10^9)",floorq(Fsum*unit*10**9),floorq(Dsum*unit*10**9))
# Uniform rounded-up allowance for all sources of error.
allowance = Q(31,10**6)
assert Q(683,10**5) < Fsum*unit < Q(685,10**5)
assert Q(811,10**5) < Dsum*unit < Q(812,10**5)
assert (Dsum*unit-allowance) > Q(117,100)*(Fsum*unit+allowance)
print("certified D/F > 1.17")
