from itertools import product
from math import factorial
from collections import defaultdict, Counter

for s in range(1, 8):
    tau = [(-1)**i.bit_count() for i in range(2**s)]
    q = [sum(t*j**r for j, t in enumerate(tau)) for r in range(s+1)]
    assert q == [0]*s + [(-1)**s * factorial(s)*2**(s*(s-1)//2)]
    print(s, q[-1])
    if s > 3:
        continue
    m = 13
    a = defaultdict(list)
    for y in product([-1,1], repeat=m):
        key = tuple(sum(t*j**r for j, t in enumerate(y)) for r in range(s+1))
        a[key].append(y)
    key, strings = max(a.items(), key=lambda z:len(z[1]))
    y = [t*x for j,t in enumerate(tau) for x in strings[j%len(strings)]]
    assert [sum(t*j**r for j,t in enumerate(y)) for r in range(s+1)] == (
        [0]*s + [key[0]*m**s*q[-1]])
    print("  test class", len(strings), "common sum", key[0])
