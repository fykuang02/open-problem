from itertools import product

def prescribed(i,j):
    x,y=sorted((abs(i),abs(j)))
    if (x,y)==(0,3):
        return 0
    return 1 if y==6 or (x==0 and y in (2,4)) else -1

P={(i,j):prescribed(i,j) for i,j in product(range(-6,7),repeat=2) if prescribed(i,j)}
assert len(P)==165
for i,j in ((3,0),(-3,0),(0,3),(0,-3)):
    assert not sum(P[i+a,j+b] for a,b in ((1,0),(-1,0),(0,1),(0,-1)))
for a,b in product(range(11),repeat=2):
    if a or b:
        assert {v*P[i+a,j+b] for (i,j),v in P.items() if (i+a,j+b) in P}=={-1,1}
print('120 displacements excluded, four local fields zero')
for sign in (1,-1):
    counts={k:[] for k in (-2,0,2)}
    for s in product((1,-1),repeat=4):
        L,R,U,D=s
        counts[L*R+sign*U*D].append(s)
    assert [len(t) for t in counts.values()]==[4,8,4]
    for rows in counts.values():
        assert all(sum(col)==0 for col in zip(*rows))
print('both local energy histograms 4 8 4, single-spin sums zero')
