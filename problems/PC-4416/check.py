"""Exact checks on graphs and short-length counterexamples. No external packages."""

def level(k):
    return {a:tuple(b for b in range(k+1) if abs(a-b)<=3<=a+b and a+b+3<=2*k and (a+b)%2)
            for a in range(k+1)}
def valid(p,G):
    return all(p[(i+1)%len(p)] in G[a] for i,a in enumerate(p))
def words(G,m):
    def grow(p):
        if len(p)==m:
            if p[0] in G[p[-1]]: yield p
        else:
            for y in G[p[-1]]:yield from grow(p+[y])
    for x in G: yield from grow([x])
def cost(p,dist,a,b):
    return sum(int((x,p[(i+dist)%len(p)])==(a,b))-int((x,p[(i+dist)%len(p)])==(b,a))
               for i,x in enumerate(p))

assert 8*(4+132+12)+3*1089 < 8*557
for k in range(7,71):
    G=level(k)
    assert all(1<=len(N)<=4 and tuple(range(min(N),max(N)+1,2))==N for N in G.values())
    for b,dirs in G.items():
        for a in dirs:
            for c in dirs:
                for d in G[c]:
                    assert valid([a,b,c,d,c,b,c,b],G)
                e=dirs[0]
                assert valid([a,b,c,b,e,b,e,b],G)
    p=[2,3,4,1,4,3,4,3]
    q=[0,3,2,3,4,3]
    assert valid(p,G) and cost(p,3,2,1)==1
    assert valid(q,G) and cost(q,2,0,2)==1
print("Interval and closure checks at levels 7 through 70 passed.")
for k in (7,8,9,15):
    G=level(k)
    for m,a,b in [(4,0,2),(6,2,1)]:
        checked=0
        for p in words(G,m):
            assert cost(p,m//2,a,b)==0
            checked+=1
        print("k =",k,"L =",m,"zero short sums over",checked,"based paths")
print("Witnesses at L = 6,8 both have cost 1.")
