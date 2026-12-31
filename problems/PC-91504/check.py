from itertools import product
L = 200
P = 4*L+4
assert 2**(L*L)*28**P < 5**(L*L//2)
print('forest count exceeds encoding bound for side', L)
D = ((0,1),(1,0),(0,-1),(-1,0))
W = ((-1,1),(1,1),(1,-1),(-1,-1))
for a,k in product(range(4), range(101)):
    b = (a+k)%4
    m = (a+k)//4
    seq = [(a+i+1)%4 for i in range(k)]
    for j in range(4):
        assert seq.count(j)==m+(j<=b)-(j<=a)
    for i in range(2):
        assert 2*sum(D[j][i] for j in seq)==W[b][i]-W[a][i]
opts = [(u,l) for u,l in product((0,1,2),(0,1)) if (u,l)!=(2,0)]
for labels in product(opts, repeat=4):
    rot = {(x,2*y+1-i):p for (x,y),pair in zip(product(range(2),repeat=2),labels)
           for i,p in enumerate(pair)}
    for v in rot:
        seen = set()
        while v in rot:
            assert v not in seen
            seen.add(v)
            v = tuple(a+b for a,b in zip(v,D[rot[v]]))
print('rotor counts checked',404,'domino forests',len(opts)**4)
