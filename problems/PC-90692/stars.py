"""Independent star evaluation by summing the outer signs directly.

Block masks are unsigned integer data extracted from the hash-pinned upstream
source. All row weights, incidence, projection and orientation conditions are
checked here. We do not use the upstream star ratios or their denominators.
"""
from pathlib import Path
import sys,ast
sys.path.insert(0,str(Path(__file__).resolve().parent))
from odd import V,adj,require,aux,shells,S,P,U,N,bits,np,Counter,defaultdict,words,sign,prod,product,rounded,oddkeys,canonical
incoming=[[j for j,x in enumerate(S)if adj(x,y)]for y in shells[3]]
outer=[[j for j,x in enumerate(shells[3])if adj(x,y)]for y in shells[4]]
require(Counter(map(len,incoming))=={1:6,2:24,3:8} and sum(map(len,incoming))==78)
families=ast.literal_eval(V.src.split('family = ')[1].splitlines()[0])
require(len(families)==78)
families.append(((0,1<<17),))
# At most 78 inner plus six outer edges. The padded common denominator
# accommodates every erased set without rational arithmetic in the loops.
d=P+U
unit=d**84
def hubsigns(r):
    typ=r[0]
    if typ==79:
        i,j,s=r[3:6]
        require(0<=i<j<38 and s in (-1,1))
        require(any(i in q and j in q for q in outer))
        return [{i:1,j:s}]
    if typ in (80,81):
        i,j,k,a,b=r[-6:-1]
        require(0<=i<38 and 0<=j<k<38 and i not in (j,k))
        require(a in (-1,1)and b in (-1,1))
        choices=[[v for v,q in enumerate(outer)if i in q and t in q]for t in (j,k)]
        require(any(u!=v for u,v in product(*choices)))
        return [{i:1,j:a},{i:1,k:b}]
    if typ==82:
        return [dict.fromkeys(outer[shells[4].index(v)],1)for v in ((1,0,3),(1,1,2))]
    if typ==83:
        x,y,q=r[-4:-1]
        require(0<=x<y<len(outer)and len(set(outer[x])&set(outer[y]))==1 and q>=0)
        lists=[]
        for j in (x,y):
            t=outer[j]
            require(len(t)in (2,3))
            z={t[0]:1}
            for h in t[1:]:
                z[h]=1-2*(q&1)
                q>>=1
            lists.append(z)
        require(q==0)
        return lists
    return []
def grouped(index):
    data=defaultdict(lambda:defaultdict(Counter))
    for r in aux[index]:
        if index==2:
            i,m,code,w=r
            require(0<=i<=78)
            hubs=[]
        else:
            typ=r[0]
            require(typ==76+index)
            i=r[1]if typ in (81,83)else 0 if typ==82 else 78
            require(0<=i<=(78 if typ in (79,80)else 77))
            m=r[2]if typ in (81,83)else r[1]
            code=0 if typ==82 else r[3]if typ in (81,83)else r[2]
            w=r[-1]
            hubs=hubsigns(r)
        require(w>0 and code>=0)
        data[i][code,tuple(tuple(q.items())for q in hubs)][m]+=w
    return data
def projector(blocks):
    used=hostile=0
    anchors=[]
    label=list(range(18))
    terms={0:1}
    for h,p in blocks:
        require(0<=h<N and 0<p<N and not (h&p) and not (used&(h|p)) and h.bit_count()<=p.bit_count())
        x=bits(p)[0]
        anchors.append(x)
        used|=h|p
        hostile|=h
        for i in bits(p|h):
            if i==x:continue
            label[i]=x
            terms.update({k^(1<<i)^(1<<x):a*(-1)**(h>>i&1)for k,a in terms.items()})
    free=bits(N-1-used)+anchors[1:]
    W=words[:1<<len(free)]
    spins=[sign[(W>>free.index(j))&1]if j in free else np.ones(len(W),dtype=np.int8)for j in label]
    lifts=sum(((W>>k)&1)<<j for k,j in enumerate(free))+(((sign[W].astype(np.int32)+1)//2)<<anchors[0])
    require(np.all(sign[lifts]<0)and len(W)*len(terms)==N//2)
    return hostile,spins,lifts,terms
def retained(blocks,hostile,keep_single):
    stars={}
    for i,labels in enumerate(incoming):
        neg=[v for v in labels if (hostile>>v)&1]
        if neg:
            require(len(neg)==1)
            pos=next(p for h,p in blocks if h>>neg[0]&1)
            opposite=[j for j in labels if pos>>j&1]
            require(opposite)
            if not keep_single:continue
            labels=[j for j in labels if j not in (neg[0],min(opposite))]
        stars[i]=labels
    return stars
def signed_sum(spins,stars,code,complete):
    # Each list takes its orientation before projection, even if two labels agree.
    special={10:4,11:4,26:6,27:15,30:10,29:15,21:11,31:15}
    for i,labels in stars.items():
        neg=None
        if len(labels)==2:neg=labels[0]
        if len(labels)==3:
            if complete:
                neg=special[i]
                require(neg in labels)
            else:
                code,j=divmod(code,3)
                neg=labels[j]
        if complete and i in special:
            neg=special[i]
            require(neg in labels)
        yield i,sum(((-1 if j==neg else 1)*spins[j] for j in labels),np.int8(0))
    require(not code)
def spin_table(n):
    return [((2*P)**j*(2*U)**(n-j)+(2*U)**j*(2*P)**(n-j))//2 for j in range(n+1)]
def outer_table(ids,stars,hubs):
    nr=len(ids)
    t=[len(stars[i])for i in ids]
    table=[spin_table(m+sum(i in q for q in hubs))for i,m in zip(ids,t)]
    values=[]
    for pins in product(*[range(n+1)for n in t][::-1]):
        a=0
        for h in product((-1,1),repeat=len(hubs)):
            v=1
            for i,n,k,r in zip(ids,t,reversed(pins),table):
                b=sum((q[i]*e==1)for q,e in zip(hubs,h)if i in q)
                v*=r[k+b]
            a+=v
        q,r=divmod(a,1<<len(hubs))
        require(r==0)
        values.append(q)
    return values
def transform(v):
    r=v.copy()
    w=len(r)
    while w>1:
        n=w//2
        t=r.reshape(-1,w)
        a=t[:,:n].copy()
        t[:,:n]+=t[:,n:]
        t[:,n:]=a-t[:,n:]
        w=n
    return r
def eval_groups(index,i,groups):
    blocks=families[i]
    hostile,spins,lift,pro=projector(blocks)
    stars=retained(blocks,hostile,index==7)
    width=len(lift)
    acc=np.zeros(width,dtype=object)
    for (code,hubpairs),weights in groups.items():
        hubs=[dict(x)for x in hubpairs]
        ids=sorted({v for q in hubs for v in q})
        require(set(ids)<=stars.keys())
        rhs=outer_table(ids,stars,hubs)
        selector=np.zeros(width,dtype=np.int32)
        npair=ntri=0
        pp=np.zeros(width,dtype=np.int8)
        pt=pp.copy()
        for u,total in signed_sum(spins,stars,code,index==6):
            deg=len(stars[u])
            if u in ids:selector+=np.int32((total+deg)//2)*prod(len(stars[j])+1 for j in ids if j<u)
            elif deg==2:npair+=1;pp+=abs(total)==2
            elif deg==3:ntri+=1;pt+=abs(total)==3
        nedge=2*npair+3*ntri+sum(len(stars[k])for k in ids)+sum(len(q)for q in hubs)
        require(nedge<=84)
        # One-leg stars without an outer hook have spin average one.
        k=pp.astype(np.int32)+(npair+1)*(pt.astype(np.int32)+(ntri+1)*selector)
        unique,where=np.unique(k,return_inverse=True)
        p2=spin_table(2)
        p3=spin_table(3)
        def value(j):
            b,s=divmod(j,npair+1)
            l,y=divmod(b,ntri+1)
            return rhs[l]*p2[0]**s*p2[1]**(npair-s)*p3[0]**y*p3[1]**(ntri-y)*d**(84-nedge)
        tab=np.array([value(int(j))for j in unique],dtype=object)
        wt=np.zeros(width,dtype=object)
        for k,w in weights.items():
            require(0<=k<width)
            wt[k]+=w
        acc+=tab[where]*transform(wt)
    co=transform(acc)
    require(max(abs(co%width))==0)
    return lift,pro,co//width
def stars(index):
    out=Counter()
    acc=np.zeros(len(oddkeys),dtype=object)
    rank={k:j for j,k in enumerate(oddkeys)}
    bykey=np.asarray([rank.get(v,-1)for v in canonical],dtype=np.int32)
    for i,groups in grouped(index).items():
        lift,pro,v=eval_groups(index,i,groups)
        for k,z in pro.items():
            idx=bykey[lift^k]
            require(min(idx)>=0)
            np.add.at(acc,idx,v*z)
    return rounded(dict(zip(oddkeys,acc)),unit)
if __name__=='__main__':
    for i in map(int,sys.argv[1:]):
        c=stars(i)
        print(i,len(c),sum(c.values()),flush=True)
