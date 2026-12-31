from itertools import product
# Test the interval compression with interlaced noncommuting axis swaps.
# Any fixed surviving subsequence sees a circular interval at each operation.
def action(g,h):
    return tuple(g[j] for j in h)
for n in (3,5,7):
    ranges=[{(i+k)%n for k in range(l)} for i in range(n) for l in range(n+1)]
    count=0
    for a,b in product(ranges,repeat=2):
        seq=[(0,1,2)]*n
        for piece,g in [(a,(0,2,1)),(b,(1,0,2))]:
            seq=[action(g,h) if i in piece else h for i,h in enumerate(seq)]
        # Removing further surviving tokens cannot create extra cyclic cuts.
        for mask in (range(n),range(0,n,2),range(1,n,2)):
            w=[seq[i] for i in mask]
            assert sum(h!=w[j-1] for j,h in enumerate(w))<=4
        count+=1
    print("Length",n,"ordered circular-interval pairs",count)
assert action((0,2,1),(1,0,2))!=action((1,0,2),(0,2,1))
