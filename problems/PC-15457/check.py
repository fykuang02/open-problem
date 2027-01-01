# Enumerate all tiles and simple oriented polygons through perimeter 12.
step=[(1,0),(0,1),(-1,0),(0,-1)]
tiles={(a,(a+t)%4,j) for a in range(4) for t in (-1,0,1) for j in (0,1)}
assert len(tiles)==24
counts={}
def visit(x,y,path,seen):
    for a,(u,v) in enumerate(step):
        z=x+u,y+v
        w=path+[a]
        if z==(0,0) and len(w)>=4:
            turn=sum((q-p+1)%4-1 for p,q in zip(w,w[1:]+w[:1]))
            assert abs(turn)==4 and turn%8==4
            counts[len(w)]=counts.get(len(w),0)+1
        elif z not in seen and len(w)<12:
            visit(*z,w,seen|{z})
visit(0,0,[],{(0,0)})
print("tile count",1+len(tiles))
print("rejected polygons",sorted(counts.items()))
