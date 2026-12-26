"""Test the two comparisons separately, in finite systems."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import atan, pi, sqrt
from random import Random

rng = Random(4450)


def exact_queue(inputs, extra, p):
    # Pair of output counts, next unused site has independent sleep blocks.
    law = {(0,extra):F(1)}
    walk = {extra:F(1)}
    coins = [(1,p),(0,1-p)]
    for k in inputs:
        new, step = defaultdict(F), defaultdict(F)
        for (u,v), mass in law.items():
            for a,b in product(coins, repeat=2):
                i, j = a[0], a[0] if u == v else b[0]
                state = (max(0,u+k-i),max(0,v+k-j))
                assert state[0] <= state[1]
                new[state] += mass*a[1]*b[1]
        for gap, mass in walk.items():
            for a,b in product(coins, repeat=2):
                g = gap+a[0]-b[0] if gap else 0
                step[g] += mass*a[1]*b[1]
        law, walk = new, step
        assert sum(law.values()) == 1 and sum(walk.values()) == 1
        for j in range(extra+len(inputs)+2):
            assert sum(m for (u,v),m in law.items() if v-u>j) <= sum(
                m for k,m in walk.items() if k>j)
    return sum(m for (u,v),m in law.items() if u == v)-walk[0]


for p in [F(1,3),F(1,2)]:
    vals = [exact_queue(seq,k,p) for seq in product(range(3),repeat=4) for k in (1,2,3)]
    print("sleep probability",p,"cases",len(vals),"coalescence gain range",min(vals),max(vals))


def poisson_half():
    t = 0.
    k = -1
    while t < 1:
        t += rng.expovariate(.5)
        k += 1
    return k


def compare():
    # Each finite run uses the same site, level and instruction randomness.
    m,n,t = 24,9,12
    init = [poisson_half() for _ in range(m)]
    particle_bound = sum(init)
    if particle_bound == 0:
        return 0
    large, small = init[:], [0]*(m-n)+init[m-n:]
    big, little = [0]*m, [0]*m
    stacks = [[] for _ in init]
    def instruction(x,j):
        while j>=len(stacks[x]):
            stacks[x].append(rng.randrange(2))
        return stacks[x][j]
    def update(count,used,x,level):
        # A negative population encodes one sleeper.
        if count[x]<level:
            return 0
        mark = instruction(x,used[x])
        used[x] += 1
        if mark:
            if count[x] == 1:
                count[x] = -1
            return 0
        count[x] -= 1
        if x == m-1:
            return 1
        count[x+1] = abs(count[x+1])+1
        return 0
    jl = js = 0
    now = 0.
    while True:
        now += rng.expovariate(2*m*particle_bound)
        if now>t:
            break
        x = rng.randrange(m)
        level = rng.randint(1,particle_bound)
        jl += update(large,big,x,level)
        js += update(small,little,x,level)
        assert big[x] >= little[x] and jl >= js
    # Deterministic stabilization on those very stacks.
    def final(start):
        q = 0
        for x in range(start,m):
            q += init[x]
            j = 0
            while q > 1:
                if not instruction(x,j):
                    q -= 1
                    # Track departures separately via position in stack.
                j += 1
            departures = sum(z == 0 for z in stacks[x][:j])
            q = departures+int(q == 1 and not instruction(x,j))
        return q
    a,b = final(m-n),final(0)
    assert js <= a <= b and jl <= b
    if not any(c>0 for c in small):
        assert js == a
    return int(jl>js)


print("100 stack comparisons, strict current order in",sum(compare() for _ in range(100)))
for x in [.1,1,4]:
    p = .5
    bound = 2/pi*atan(sqrt(2*p*(1-p)/(p*(2-p)*(32*(1+x)-1))))
    print("x",x,"asymptotic no-arrival lower bound %.8f" % bound)
