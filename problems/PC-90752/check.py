"""Enumerate the actual 3D box n=1 and two planar controls."""
from collections import Counter
from itertools import product
from fractions import Fraction as Q


def test(d, n):
    vertices = sorted(product(range(-n,n+1), repeat=d),
                      key=lambda x: (-max(map(abs,x)), sum(x)%2))
    color = {}
    adj = {x: [y for y in vertices if sum(abs(a-b) for a,b in zip(x,y)) == 1]
           for x in vertices}
    fixed = {v for v in vertices if max(map(abs,v))==n and sum(v)%2 == 0}
    root = min(fixed)
    origin = (0,)*d
    total = 0
    bias, link = Counter(), Counter()
    words = set()

    def visit():
        nonlocal total
        if len(color)<len(vertices):
            x = vertices[len(color)]
            for k in ([0] if x in fixed else range(3)):
                if all(color.get(y)!=k for y in adj[x]):
                    color[x] = k
                    visit()
                    del color[x]
            return
        total += 1
        h = {root: 0}
        stack = [root]
        for v in stack:
            for w in adj[v]:
                a = h[v]+(1 if (color[w]-color[v])%3==1 else -1)
                if w not in h:
                    h[w] = a
                    stack.append(w)
                assert h[w] == a
        assert all(h[x]==0 for x in fixed)
        assert all(abs(h[x])<=1 for x in vertices if max(map(abs,x))==n)
        # Reach the fixed boundary using the two chosen colours.
        contact = set(fixed)
        stack = list(contact)
        for x in stack:
            for y in adj[x]:
                if y not in contact and color[y]!=2:
                    stack.append(y)
                    contact.add(y)
        for x in vertices:
            i = sum(x)%2
            bias[x] += int(color[x]==i)-int(color[x]==1-i)
            if x in contact:
                assert color[x] == i
                link[x] += 1
        words.add(tuple(color[x] for x in vertices))

    visit()
    assert total == len(words)
    assert all(bias[x]==link[x] for x in vertices)
    assert sum(w[vertices.index(origin)] == 2 for w in words) == sum(
        w[vertices.index(origin)] == 1 for w in words)
    p = Q(1,3)+Q(2*bias[origin],3*total)
    print(f"d={d}, n={n}: words={total}, origin colour zero={p}, contact={Q(link[origin],total)}")
    if d==3:
        assert p == Q(32,33)


test(2,1)
test(2,2)
test(3,1)
