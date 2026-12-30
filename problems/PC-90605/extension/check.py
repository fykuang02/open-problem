"""Direct simple paths and minimum vertex cuts in a four-by-three strip."""


def paths(w,h,starts,end,moves):
    results=set()
    def visit(x,y,mask):
        bit=1<<(x+w*y)
        if mask&bit:return
        mask|=bit
        if end(x,y):
            results.add(mask)
            return
        for dx,dy in moves:
            if 0<=x+dx<w and 0<=y+dy<h:visit(x+dx,y+dy,mask)
    for x,y in starts:visit(x,y,0)
    res=[]
    for m in sorted(results,key=int.bit_count):
        if not any(a&m==a for a in res):res.append(m)
    return res

side=[(1,0),(-1,0),(0,1),(0,-1)]
king=side+[(1,1),(-1,1),(1,-1),(-1,-1)]
w,h=4,3
rows=paths(w,h,[(0,y) for y in range(h)],lambda x,y:x==w-1,side)
cols=paths(w,h,[(x,0) for x in range(w)],lambda x,y:y==h-1,king)
def packing(free,ps):
    return max([0]+[1+packing(free^p,ps[i+1:]) for i,p in enumerate(ps) if p&free==p])
counts=[0]*(h+1)
for mask in range(1<<(w*h)):
    num=packing(mask,rows)
    cut=min((mask&a).bit_count() for a in cols)
    assert num==cut
    counts[num]+=1
print("4 by 3 strip: mask counts by packing number",counts)
# A healthy path from the center cannot escape against either pair of barriers.
n=5
top=[p<<(3*n) for p in paths(n,2,[(0,0),(0,1)],lambda x,y:x==n-1,side)]
east=[sum(1<<(i//n+3+n*(i%n)) for i in range(2*n) if p>>i&1)
      for p in paths(n,2,[(0,0),(0,1)],lambda x,y:x==n-1,side)]
exits=paths(n,n,[(2,2)],lambda x,y:x==n-1 or y==n-1,[(1,0),(0,1)])
for a in top:
    for b in east:
        assert a&b
        assert all(p&(a|b) for p in exits)
print("5 by 5 box: crossing pairs",len(top)*len(east),"minimal escape masks",len(exits))
