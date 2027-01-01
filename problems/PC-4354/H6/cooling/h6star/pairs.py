"""A common CAR bound for the long-range quadratic response."""
from project import *
from math import isqrt
def orbit(site):
    (a,b),(c,d)=site
    x=abs(a-c);y=abs(b-d)
    req(x+y>0)
    return tuple(sorted((x,y)))
def norb(t):
    return 4 if 0 in t or t[0]==t[1] else 8
def sq(r):
    d=10**16
    a=isqrt((r*d*d).__floor__())
    return F(a+int(a*a<r*d*d),d)
def channel(p,q):
    # Detect a hop times a conditional occupancy at either end.
    a=p&~q;b=q&~p
    if a.bit_count()!=1 or b.bit_count()!=1:return
    i=a.bit_length()-1;j=b.bit_length()-1
    if i%2!=j%2 or i//2==j//2:return
    common=p&q
    u=1<<(i^1);v=1<<(j^1)
    req(common&~(u|v)==0)
    # Move c_i^+ c_j past the occupancy projection on common.
    e=common.bit_count()*(common.bit_count()+1)//2+(common>>(i+1)).bit_count()+(common>>(j+1)).bit_count()
    return i%2,int(bool(common&u)),int(bool(common&v)),(-1)**e
def pair_bound(g,d,kind):
    bands=defaultdict(int);err=F(0);remain=F(0);pure=defaultdict(int)
    for site,rows in g.items():
        if len(site)!=2:continue
        key=orbit(site)
        co,er,z=coeffs(site,rows,d)
        err+=er
        rest=[]
        for p,q,v in co.tolist():
            y=channel(p,q)
            if y is None or kind==1 and (y[1] or y[2]):rest.append((p,q,v));continue
            s,u,b,tau=y
            if not u and not b:pure[s,key]+=v*tau
            for i in range(u,2):
                for j in range(b,2):
                    bands[s,key,i,j]+=v*tau
                    bands[s,key,j,i]+=v*tau
        if rest:
            remain+=max(eigen(m) for m in blocks(site,np.array(rest,np.int64)))
    cost=F(0)
    for s in range(2):
        if kind==1:
            r=sum(F(v*v,norb(t)*D**2) for (l,t),v in pure.items() if l==s)
        else:
            r=max(sum(F(v*v,norb(t)*(2*D)**2) for (l,t,i,j),v in bands.items() if l==s and j==b) for b in (0,1))
        cost+=sq(r)/2
    print(kind,'CAR',float(cost)*1e6,'rest',float(remain)*1e6,'round',float(err),'sum',float(cost+err+remain)*1e6,flush=True)
    return cost+err+remain
if __name__=='__main__':
    for j in (5,4):
        g,d,v=group(j)
        for k in (1,2):pair_bound(g,d,k)
