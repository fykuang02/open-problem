"""Exact Markov-additive variance test on a lifted continuous-time chain.
All rates, stationary weights, current cumulants and memory tests are rational.
Only the final entropy and lower bound comparisons use floating point.
"""
from fractions import Fraction as F
from math import log, sinh


def solve(rows):
    # Final row replaces the redundant Poisson equation by h(0)=0.
    n = len(rows)
    rows[-1] = [F(1)]+[F(0)]*n
    for j in range(n):
        k = next(k for k in range(j,n) if rows[k][j])
        rows[j],rows[k] = rows[k],rows[j]
        v = rows[j][j]
        rows[j] = [x/v for x in rows[j]]
        for i in range(n):
            if i!=j:
                rows[i] = [x-rows[i][j]*y for x,y in zip(rows[i],rows[j])]
    return [r[-1] for r in rows]


def example(d):
    # Six marked states and one copy of the hub for each last label.
    states = [(a,l) for a in range(3) for l in (-1,1,0)]
    R = 3+d
    pi = [F(1,2)/R if l else d/(3*R) for a,l in states]
    assert sum(pi)==1
    n = len(states)
    w = [[F() for _ in states] for _ in states]
    reward = [[0 for _ in states] for _ in states]
    for i,(a,l) in enumerate(states):
        for k,(b,m) in enumerate(states):
            delta = (b-a+1)%3-1
            if not l and m:
                w[i][k] = F(1,2)
            elif l and not m and a==b:
                w[i][k] = d
            elif l and m==l and delta:
                w[i][k] = 2+l*d if delta==1 else 1-l*d
            reward[i][k] = delta
    q = [row[:] for row in w]
    for i in range(n):
        q[i][i] = -sum(w[i])
    assert all(sum(pi[i]*q[i][k] for i in range(n))==0 for k in range(n))
    f = [sum(x*y for x,y in zip(row,drow)) for row,drow in zip(w,reward)]
    j = sum(x*y for x,y in zip(pi,f))
    h = solve([q[i][:]+[j-f[i]] for i in range(n)])
    assert all(sum(q[i][k]*h[k] for k in range(n))==j-f[i] for i in range(n))
    v = sum(pi[i]*w[i][k]*(reward[i][k]+h[k]-h[i])**2
            for i in range(n) for k in range(n))
    assert j==3/R
    C = (3/R)/R + (d/R)/3
    # Physical entropy is calculated before the hub is lifted.
    sigma = j/2 * sum((1+2*l*d)*log((2+l*d)/(1-l*d)) for l in (-1,1))
    A = log((2+d)/(1-d))
    cap = 2*j*j/v
    bound = 2*j*j/(v-j*j*C) * A/sinh(A)
    # Correlation of successive signed label changes in the event-indexed chain.
    memory = (3/(3+2*d))*(3/(3+d))*(2*d/3)**2
    assert memory>0 and bound<sigma
    if d<=F(1,1000):
        assert bound>cap
    print(str(d), *(f"{float(x):.9f}" for x in (j,v,C,sigma,cap,bound)), f"{float(memory):.3g}")


print("delta j v C sigma 2j^2/v bound sign_cov")
for k in (5,20,100,1000,10000,100000):
    example(F(1,k))
