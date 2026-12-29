from itertools import product
from fractions import Fraction

def closure(x, n):
    x = set(x)
    while True:
        y = {(i,j) for i,j in product(range(n), repeat=2)
             if ((i-1,j) in x or (i+1,j) in x) and
                ((i,j-1) in x or (i,j+1) in x)}
        if y <= x:
            return x
        x |= y

def merge(x):
    parts = [{v} for v in x]
    while True:
        for i, a in enumerate(parts):
            for j, b in enumerate(parts[:i]):
                if any(max(abs(u[0]-v[0]), abs(u[1]-v[1])) <= 1
                       for u in a for v in b):
                    xx, yy = zip(*(a|b))
                    parts[j] = set(product(range(min(xx),max(xx)+1),
                                           range(min(yy),max(yy)+1)))
                    parts.pop(i)
                    break
            else:
                continue
            break
        else:
            return set().union(*parts)

n = 3
for word in product((0,1), repeat=n*n):
    s = {divmod(i,n) for i,v in enumerate(word) if v}
    assert closure(s,n) == merge(s)
print("all 3 by 3 seed sets checked", 2**(n*n))
count = 0
for n in range(9,42):
    for w in range(3,n):
        for d in range(1,w+1):
            ok = sum(x//w < n//w and x%w+d<=w for x in range(n))
            assert n-ok <= Fraction(n*d,w)+w
            count += 1
print("one-axis tile seam counts checked", count)
