"""Direct 128-core-spin cross-check of the signed and displaced terms."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from odd import V,central,Counter,defaultdict,np,require,B,S,C,adj,P,U,M,N,G,bits
def spin(x,k):return (-1)**((x&k).bit_count())
def plane(e,v):
    a,b,c=v
    if e==2:return (1-a,b,c),a<=0
    if e==3:return (2-a,b,c),a<1
    if e==4:return (1+b,a-1,c),a-b<1
    raise ValueError(e)
def pairs(e):
    for i,x in enumerate(B):
        y,ok=plane(e,x)
        if ok and y in B:yield i,B.index(y)
def direct_F(x):
    val=-M*spin(x,1)
    for a,b,w in V.eq:val+=w*(spin(x,b)-spin(x,a))
    for e,m,h,w in V.fold:
        if e<2:continue
        z=w*spin(x,m)
        for d,(i,j)in enumerate(pairs(e)):
            z*=1+(-1)**(h>>d&1)*spin(x,(1<<i)+(1<<j))
        val-=z
    return val
def check():
    edges=[(i,j)for i,x in enumerate(B)for j,y in enumerate(B)if i<j and adj(x,y)]
    require(len(edges)==36)
    active={}
    tests={}
    for e in (2,3,4):
        active[e]=[(i,j)for i,j in edges if any(plane(e,B[t])[0]not in B for t in (i,j))]
        crosses=[(i,j)for i,j in pairs(e)if i<7<=j]
        visible=[(i,j)for i,j in pairs(e)if i>=7]
        arms=[i for i,x in enumerate(C)if plane(e,x)[0]not in B]
        by=defaultdict(Counter)
        for t,h,k,a,v,w in V.strip:
            if t!=e:continue
            y=a<<7
            for i,j in crosses:
                if y>>j&1:y^=(1<<i)+(1<<j)
            for i in bits(k):y^=1<<arms[i]
            by[h,v][y]+=w<<(len(crosses)+len(visible))
        tests[e]=crosses,visible,by
    states=[0,N-1]+[1<<i for i in range(18)]+[(i*87123)%N for i in range(1,29)]
    require(len(set(states))==48)
    F,_=central()
    p=defaultdict(Counter)
    for a,w in F.items():p[a&127][a>>7]+=w
    s=np.asarray(states,dtype=np.int32)
    expect=V.core(p,s)
    groups=defaultdict(list)
    for e,h,k,a,v,w in V.strip:groups[e,h,k].append((a,v,w))
    deriv=sum(V.strip_value(*group,rows,states=s)for group,rows in groups.items())
    def flags(x,ps):return sum((1<<i)for i,(a,b)in enumerate(ps)if ((x>>a)^(x>>b))&1)
    def agreement(x,bonds):return sum(not (((x>>i)^(x>>j))&1)for i,j in bonds)
    for state,f0,d0 in zip(states,expect,deriv):
        y=d=0
        for core in range(128):
            x=(state<<7)+core
            r=agreement(x,edges)
            y+=direct_F(x)*P**r*U**(36-r)
            for e,bonds in active.items():
                cross,vis,by=tests[e]
                rows=by.get((flags(x,cross),flags(x,vis)),{})
                n=sum(spin(x,m)*w for m,w in rows.items())
                r=agreement(x,bonds)
                t=len(bonds)
                d+=n*(7-2*core.bit_count())*(2*P)**r*(2*U)**(t-r)*(P+U)**(30-t)
        require(y==f0 and d==128*d0)
    print('directly summed shell assignments',len(states),'core configurations',128*len(states),'exact signed and derivative agreement')
if __name__=='__main__':check()
