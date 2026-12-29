from itertools import combinations, product
from math import comb

def gain(marked, m):
    # Longest path via relaxation. A simple optimum uses <= |V|-1 edges.
    vals = []
    for back in (False, True):
        score = {(0,0): 0}
        for _ in range((m+1)**2):
            changed = False
            for i,j in product(range(m+1), repeat=2):
                for x,y in ((i+1,j),(i,j+1)):
                    if max(x,y) > m:
                        continue
                    a, b = (i,j), (x,y)
                    if a in score and score[a]+((a,b) in marked)>score.get(b,-1):
                        score[b] = score[a]+((a,b) in marked)
                        changed = True
                    if back and b in score and score[b]-1>score.get(a,-1):
                        score[a] = score[b]-1
                        changed = True
            if not changed:
                break
        vals.append(score[m,m])
    return vals[1]-vals[0]

for m in (2,3):
    edges = [((i,j), (x,y)) for i,j in product(range(m+1), repeat=2)
             for x,y in ((i+1,j),(i,j+1)) if max(x,y)<=m]
    val = sum(gain(set(group),m) for group in combinations(edges,4))
    assert val == 2*m*(comb(m+2,4)+2*comb(m+1,4)+comb(m,4))
    print("m", m, "H4", val)
for left in (True, False):
    slots = [0]*5
    for f,l,h in product((0,1), repeat=3):
        for t in range(5):
            rows = list(range(2,23,5))
            extra = rows.pop(t)
            data = [(13-f, f), (13, 0), (12, 0), (12, l)]
            e = {((i,j),(i+d,j+1-d)) for (i,d),j in zip(data,rows)}
            i = 2 if left else 22
            e.add(((i,extra),(i+h,extra+1-h)))
            slots[t] += gain(e,25)
    assert slots == ([8,0,0,8,8] if left else [8,8,0,0,8])
    print("left" if left else "right", "gain sums by slot", slots)
