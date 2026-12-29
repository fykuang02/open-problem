from itertools import product

# Worst case outside the cross. Test both propagation direction choices,
# including a one-cell-thick witness, using sparse hits on every short line.
def close(active, domain):
    t = 0
    while True:
        add = {(i,j) for i,j in domain-active
               if ((i-1,j) in active or (i+1,j) in active) and
               ((i,j-1) in active or (i,j+1) in active)}
        if not add:
            return active, t
        active |= add
        t += 1

n = 17
J = {(i,j) for i,j in product(range(n),repeat=2)
     if 5<=i<=11 or 5<=j<=11}
count = peak = 0
for d in (2,3,4):
    for a,r in product(range(1,d),range(d)):
        hits = {(i,j) for i,j in J if (i+j+r)%d == 0}
        for length,width in ((d,a),(a,d)):
            for i,j in product(range(5,13-length),range(5,13-width)):
                seed = set(product(range(i,i+length),range(j,j+width)))
                full,t = close(seed | hits,J)
                assert full == J and t <= len(J)
                count += 1
                peak = max(peak,t)
print("cross configurations", count, "sites", len(J), "max steps", peak)

# Check nearest-neighbour versus diagonal crossing dichotomy on small strips.
def crosses(s,n,m,diag):
    reach = {(x,y) for x,y in s if x==0}
    while True:
        t = {(x+a,y+b) for x,y in reach for a,b in product(range(-1,2),repeat=2)
             if diag or abs(a)+abs(b)<=1} & s
        if t <= reach:
            return any(x == n-1 for x,y in reach)
        reach |= t
grid = list(product(range(4),range(3)))
for w in product((0,1),repeat=len(grid)):
    good = {z for z,x in zip(grid,w) if x}
    bad = {(j,i) for i,j in set(grid)-good}
    assert crosses(good,4,3,False) != crosses(bad,3,4,True)
print("strip colourings", 2**len(grid))
