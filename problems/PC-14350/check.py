"""Exercise the relative-face reconstruction on nontrivial synthetic lists."""
from fractions import Fraction as F
from itertools import product

centers = [F(3**k, 1) for k in range(8)]
diffs = [a-b for a,b in product(centers, repeat=2) if a != b]
assert len(set(diffs)) == len(diffs)

def pairs(ids, origin):
    ans = []
    for i,j in zip(ids, ids[1:]):
        s = 1 if centers[j] > centers[i] else -1
        hits = (centers[i]+F(s,2)-origin, centers[j]-F(s,2)-origin)
        x, y = hits[0]-F(s,2), hits[1]+F(s,2)
        ans.append((y-x, x))
    return ans

for dx in (F(13,7), F(-25,3), F(0)):
    left = pairs([0,4,1,5,2], F(-2,3))
    right = pairs([3,7,1,5,0], F(-2,3)+dx)
    guesses = [x-y for d,x in left for e,y in right if d == e]
    assert guesses == [dx]
    print("unique displacement", guesses[0])
