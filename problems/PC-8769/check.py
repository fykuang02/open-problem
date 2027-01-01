from fractions import Fraction as F
from itertools import product
from collections import deque

# Discrete orthogonal expansion, normalized by sum of squares.
maxratio = F(0)
for v in product(range(-1,2), repeat=8):
    x = list(map(F,v))
    energy = sum(u*u for u in x)-sum(x)**2/8
    total = 0
    l = 1
    while len(x)>1:
        total += l*sum((b-a)**2 for a,b in zip(x,x[1:]))
        x = [(a+b)/2 for a,b in zip(x[::2],x[1::2])]
        l *= 2
    assert total <= 48*energy
    if energy:
        maxratio = max(maxratio,total/energy)
print("dyadic tests",3**8,"maximum ratio",maxratio)

# Forbidden sites on each clipped perimeter, including tips on strip face.
cases = 0
for width in (17,23,30):
    for x in range(width+1):
        for r in range(2,9):
            todo = deque([(x,0)])
            seen = set(todo)
            while todo:
                i,j = todo.popleft()
                assert max(abs(i-x),abs(j)) <= r
                for u,w in [(i-1,j),(i+1,j),(i,j+1),(i,j-1)]:
                    if not 0<=u<=width or (u==i and i in (0,width)):
                        continue
                    if abs(w)==r or (abs(u-x)==r and u not in (0,width)):
                        continue
                    if (u,w) not in seen:
                        seen.add((u,w))
                        todo.append((u,w))
            cases += 1
print("strip separation cases", cases)
