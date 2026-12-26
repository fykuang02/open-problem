from fractions import Fraction as F
from itertools import product

# Fixed nonregular tree. Boundary at depth four, individual early leaves.
children = {0:[1,2],1:[3,4],2:[5,6],3:[7,8],5:[9],6:[10],
            7:[11,12],9:[13],10:[14,15]}
depth = {0:0}
for v in range(16):
    for i in children.get(v, ()):
        depth[i] = depth[v]+1
leaves = [i for i in depth if depth[i] == 4]

def solve(W, boundary, cut):
    def descend(v):
        if v in cut:
            return boundary[v], 1
        candidates = [(F(0), 0)]
        for i in children.get(v, ()):
            x, active = descend(i)
            candidates.append((W[i]-x, active))
        return max(candidates)
    return descend(0)

tested = 0
for trial in range(21):
    # Integer weights with distinct low-order bits.
    W = {i: ((i*7+trial*13+i*trial)%11+1)*2**18+2**i for i in range(1,16)}
    cap = 12*2**18
    values = [solve(W,dict(zip(leaves,bits)),leaves)[0]
              for bits in product((0,cap),repeat=len(leaves))]
    cut = [7, 13, 14, 15]  # depths three and four
    def calc(t):
        return solve(W,{v: cap*(1-t if depth[v]%2 else t) for v in cut},cut)
    assert calc(0)[0] <= min(values) <= max(values) <= calc(1)[0]
    for j in range(53):
        t = F(2*j+1,106)
        eps = F(1,10**13)
        x, active = calc(t)
        assert calc(t+eps)[0]-x == cap*eps*active
        tested += 1
print("tree instances",21,"boundary deletions",21*2**len(leaves))
print("exact interpolation slope tests",tested)
