"""Integer certificate for the Heisenberg ring witness. No external packages."""
from math import comb,factorial
from functools import lru_cache
M=11
K=68
S=10**28
B=10**9
L0=12
START=698627000
def ceil(a,b):return -(-a//b)
def diagram(n):
    # Legs 0..n-1 are top, n..2*n-1 bottom.
    init=tuple(list(range(n,2*n))+list(range(n)))
    ids={init:0}
    legs=[init]
    edges=[]
    tr=[]
    var=[]
    for p in legs:
        counts={}
        for j in range(n-1):
            a,b=p[j:j+2]
            if a==j+1:
                dest=p;weight=2
            else:
                q=list(p)
                q[j]=j+1;q[j+1]=j
                q[a]=b;q[b]=a
                dest=tuple(q);weight=1
            if dest not in ids:
                ids[dest]=len(legs);legs.append(dest)
            z=ids[dest];counts[z]=counts.get(z,0)+weight
        edges.append(list(counts.items()))
        unseen=set(range(n));circles=0;sq=0
        while unseen:
            j=next(iter(unseen));leg=j;total=0
            while leg%n in unseen:
                unseen.remove(leg%n)
                total+=(1 if leg%n%2==0 else -1)
                leg=(p[leg]+n)%(2*n)
            assert abs(total)<=1
            circles+=1;sq+=total**2
        tr.append(1<<circles)
        var.append(sq<<circles)
    assert len(legs)==comb(2*n,n)//(n+1)
    v=[1]+[0]*(len(legs)-1)
    a=[];b=[]
    for k in range(K+1):
        a.append(sum(i*j for i,j in zip(v,tr)))
        b.append(sum(i*j for i,j in zip(v,var)))
        if k==K:break
        w=[0]*len(v)
        for value,targets in zip(v,edges):
            if value:
                for j,weight in targets:w[j]+=value*weight
        v=w
    return a,b
def connected():
    raw={};pieces={}
    for n in range(1,M+1):
        a,b=diagram(n)
        raw[n]=a[:],b[:]
        for i in range(1,n):
            x,y=pieces[i];u,v=raw[n-i]
            for k in range(K+1):
                for j in range(k+1):
                    m=comb(k,j)
                    a[k]-=m*x[j]*u[k-j]
                    b[k]-=m*(x[j]*v[k-j]+y[j]*u[k-j])
        assert all(0<=b[k]<=n*a[k] and (k>=n-1 or a[k]==0) for k in range(K+1))
        assert a[n-1]==2*factorial(n-1)
        pieces[n]=a,b
        print('sites',n,'diagrams',comb(n*2,n)//(n+1),'full-cover variance trace at first order',b[n-1],flush=True)
    return pieces
def tail(u): # u/ B
    assert u<(K+2)*B
    return ceil(S*u**(K+1)*(K+2)*B,B**(K+1)*factorial(K+1)*((K+2)*B-u))
def value(seq,n,beta):
    return sum(S*x*beta**k//((1<<(n+k))*factorial(k)*B**k) for k,x in enumerate(seq))
@lru_cache(None)
def data(beta):
    low=[];high=[];pos=[];neg=[]
    exp=sum(ceil(S*beta**k,B**k*factorial(k)) for k in range(K+1))+tail(beta)
    t=ceil(exp-S,4)
    for n in range(1,M+1):
        a,v=pieces[n]
        h=[3*y-2*n*x for x,y in zip(a,v)]
        lo=value(a,n,beta)
        err=tail(beta*(n-1))
        low.append(lo);high.append(lo+K+1+err)
        pos.append(value([max(0,x) for x in h],n,beta)+K+1+n*err)
        neg.append(value([max(0,-x) for x in h],n,beta))
    def evalroot(r,up):
        q=ceil(r*t,S)
        s=0
        for n,x in enumerate(high if up else low,1):
            s+=(ceil if up else intdiv)(x*r**n,S**n)
        if up:s+=ceil(high[-1]*r**M*q,S**M*(S-q))
        return s
    def bisect(up):
        l,r=0,S
        while r-l>1:
            mid=(r+l)//2
            if evalroot(mid,up)<S:l=mid
            else:r=mid
        return l if up else r
    return t,bisect(True),bisect(False),high[-1],pos,neg
def intdiv(a,b):return a//b
def certify(lo,hi):
    _,_,R,_,_,neg=data(lo)
    t,r,_,h,pos,_=data(hi)
    q=ceil(t*R,S)
    if q>=S:return None
    top=sum(ceil(x*R**n,S**n)-y*r**n//S**n for n,(x,y) in enumerate(zip(pos,neg),1))
    top+=ceil(h*R**M*q*((M+1)*S-M*q),S**M*(S-q)**2)
    if top>=0:return None
    # For L >= L0 use [L(L+1)+14L+2/(1-q)] q^L.
    if (L0+2)*q>=L0*S:return None
    error=ceil(((L0*(L0+1)+14*L0)*(S-q)+2*S)*q**L0,S**(L0-1)*(S-q))
    margin=(-top)*(S-q)//S-error
    if margin>0:return margin
    return None
def verify(lo,hi):
    result=certify(lo,hi)
    if result:return [result]
    assert hi-lo>1,(lo,hi)
    m=(lo+hi)//2
    return verify(lo,m)+verify(m,hi)
def ring(n):
    # On even rings rotate one sublattice. Each unlike pair contributes I plus interchange.
    seen=set()
    coeff=[0]*(K+1)
    full=(1<<n)-1
    masks=[(1<<i) | (1<<((i+1)%n)) for i in range(n)]
    graph={}
    for j in range(1<<n):
        row=[j^p for p in masks if j&p not in (0,p)]
        graph[j]=row
    for x in range(1<<n):
        if x in seen:continue
        orbit=set()
        for w in [x,int(format(x,'0%db'%n)[::-1],2)]:
            for j in range(n):
                t=((w<<j)&full)|(w>>(n-j))
                orbit.update([t,t^full])
        assert not (seen&orbit)
        seen.update(orbit)
        v={x:1}
        fac=len(orbit)*(3*(n-2*x.bit_count())**2-2*n)
        for k in range(K+1):
            coeff[k]+=fac*v.get(x,0)
            if k==K:break
            nxt={}
            for j,val in v.items():
                row=graph[j]
                nxt[j]=nxt.get(j,0)+len(row)*val
                for y in row:nxt[y]=nxt.get(y,0)+val
            v=nxt
    assert len(seen)==1<<n and coeff[0]==n<<n
    def bound(l,r):
        up=value([max(t,0) for t in coeff],n,r)+K+1
        up-=value([max(-t,0) for t in coeff],n,l)
        up+=3*n*n*tail(n*r)
        if up<0:return [up]
        assert r-l>1,(l,r)
        mid=(l+r)//2
        return bound(l,mid)+bound(mid,r)
    cert=bound(START,3*B//2)
    print('ring',n,'intervals',len(cert),'least slack on grid',-max(cert))
if __name__=='__main__':
    pieces=connected()
    margins=verify(START,3*B//2)
    print('beta start in billionths',START,'size threshold',L0,'intervals',len(margins))
    print('minimum margin in units of 1e-28',min(margins))
    for n in range(4,L0,2):ring(n)
