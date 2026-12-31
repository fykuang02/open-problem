"""Integer transfer calculation for a ferromagnetic collar. The scale cancels in the ratio."""
from fractions import Fraction
from collections import Counter
dirs=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def graph(r):
    verts=set()
    edges=set()
    core=set()
    for x in range(-r,r+1):
        for y in range(-r,r+1):
            if abs(x+y)>r: continue
            v=[(3*x+a+c,3*y+b+d) for (a,b),(c,d) in zip(dirs,dirs[1:]+dirs[:1])]
            verts.update(v)
            for p,q in zip(v,v[1:]+v[:1]):
                e=tuple(sorted((p,q)))
                edges.add(e)
                if x==y==0:core.add(e)
    assert len(verts)==6*(r+1)**2
    deg=Counter(a for e in edges for a in e)
    assert all(2<=deg[v]<=3 for v in verts)
    def dist2(u,v):
        a=u[0]-v[0]; b=u[1]-v[1]
        return a*a+a*b+b*b
    assert edges=={(u,v) for u in verts for v in verts if u<v and dist2(u,v)==3}
    return sorted(verts),edges,core,deg
def ratio(r,num,den):
    verts,edges,core,deg=graph(r)
    def partition(all_edges):
        pairs=edges if all_edges else edges-core
        frontier=[]
        state={0:1}
        width=0
        for v in verts:
            past=[i for i,u in enumerate(frontier) if (u,v) in pairs]
            nex=[u for u in frontier+[v] if any((u,w) in pairs for w in verts if w>v)]
            rem=[i for i,u in enumerate(frontier+[v]) if u not in nex]
            masks=[(1<<i)-1 for i in rem[::-1]]
            weights={}
            for s in [0,1]:
                for m in range(len(past)+1):
                    b=m if s else len(past)-m
                    weights[s,m]=(den+(1 if s else -1)*num)**(3-deg[v])*(den+num)**b*(den-num)**(len(past)-b)
            new={}
            for k,Z in state.items():
                m=sum((k>>i)&1 for i in past)
                for s in [0,1]:
                    a=k+(s<<len(frontier))
                    for mask in masks:a=(a&mask)|((a>>1)&~mask)
                    new[a]=new.get(a,0)+Z*weights[s,m]
            frontier=nex
            width=max(width,len(frontier))
            state=new
        assert set(state)=={0}
        return state[0],width
    A,w=partition(True)
    B,v=partition(False)
    print("radius",r,"sites",len(verts),"width",max(v,w))
    return Fraction(A,B*den**6)
x=Fraction(57901,100000)
z=ratio(6,x.numerator,x.denominator)
M=Fraction(2151,1000)
assert z<M
assert 27*x**6<1+x**6/M
print("M_6 times 10^8 rounded down", z*10**8//1)
print("rational comparison passed")
# GM old odds dilution factor multiplying x in denominator
# y_old=x/(1+(1+x)/2*(1/alpha-1)), 1/alpha=(1+x^6/64)^(1/6)
# concavity supplies a lower estimate for y_old
u=Fraction(5775,10000)
assert 3*u**2>(1+(1+u)/2*(u**6/384))**2
print("old sufficient test fails at 0.5775")
