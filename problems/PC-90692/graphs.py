"""Rebuild a binary contraction tree for each signed graph, independently of the upstream runtime."""
from pathlib import Path
from collections import Counter,defaultdict
import itertools as it,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify import B,S,U,require,bits,unpack,src,root
graphs=unpack(src,'WITNESS = """')[4]
def edges(records):
    p,neg,keep,pin,perm,skip,R,tests=records
    p=[tuple(v)for v in p]
    n=len(p)
    require(n<=1000 and sorted(perm)==list(range(n)) and keep==(1<<18)-1 and 0<pin<=keep)
    require(all(sum(map(abs,v))>=2 and len(v)==3 for v in p))
    require(U<R<2*U and R**3<4*U**3 and neg&skip==0)
    marks=[p.index(x)for x in S]
    fixed=[marks[i]for i in bits(pin)]
    live=[x for x in reversed(marks)if x not in fixed]
    elim=[i for i in perm if i not in marks]
    rank={r:i for i,r in enumerate(elim+live+fixed)}
    require(len(rank)==n)
    cnt=0
    previous=defaultdict(list)
    seen=set()
    bonds=[]
    for i,x in enumerate(p):
        left=[]
        for j in range(3):
            for s in (-1,1):
                y=list(x);y[j]+=s
                left.extend(previous[tuple(y)])
        for k in sorted(left):
            if not skip>>cnt&1:
                key=tuple(sorted((x,p[k])))
                require(key not in seen)
                seen.add(key)
                l,r=sorted((rank[i],rank[k]))
                bonds.append((l,r,(neg>>cnt)&1))
            cnt+=1
        previous[x].append(i)
    require(len(bonds)<=2250 and (neg|skip)>>cnt==0)
    return len(elim),n-len(fixed),bonds,[marks.index(k)for k in live+fixed]
def dag(record):
    n,m,bonds,out=edges(record)
    # Form the variable elimination tape, then merge consecutive unary eliminations.
    sc=[];queues=[[]for i in range(n+1)];leaves=[];tree={}
    for a,b,s in bonds:
        v={x for x in (a,b)if x<m}
        queues[min(n,a)].append(len(sc));sc.append(v)
        leaves.append((set(v),sum(1<<(x-m)for x in (a,b)if x>=m),(),s))
    for i,child in enumerate(queues):
        v=set().union(*(sc[j]for j in child))
        require(child and len(v)<=24)
        if i<n:
            require(min(v)==i);v.remove(i)
            queues[min(v|{n})].append(len(sc))
        else:require(v==set(range(n,m)))
        cells=[i]if i<n else []
        if cells and len(child)==1 and child[0]in tree and len(tree[child[0]][1])<4:
            child,prev=tree.pop(child[0])
            cells=prev+cells
        tree[len(sc)]=(child,cells)
        sc.append(v)
    def combine(arr,child,eliminate):
        live=set(child)
        drop=set(eliminate)
        def push(x,remove):
            scope=set().union(*(arr[j][0]for j in x))
            mask=0
            for j in x:mask|=arr[j][1]
            require(remove<=scope)
            i=len(arr)
            arr.append((scope-remove,mask,tuple(x),0))
            live.difference_update(x)
            drop.difference_update(remove)
            live.add(i)
        while True:
            single=[]
            for j in live:
                others=set().union(*(arr[k][0]for k in live-{j}))
                single.append((j,(drop&arr[j][0])-others))
            for j,t in single:
                if t:push([j],t)
            if len(live)==1:
                require(not drop)
                return next(iter(live))
            def score(pair):
                a,b=pair
                x,y=arr[a][0],arr[b][0]
                shared=(x&y&drop)-set().union(*(arr[j][0]for j in live-{a,b}))
                return (len((x|y)-shared),len(x|y),a,b,shared)
            _,_,a,b,t=min(map(score,it.combinations(live,2)))
            push([a,b],t)
    old=list(leaves);where={i:i for i in range(len(leaves))}
    for k,(child,remove)in tree.items():
        where[k]=combine(old,[where[j]for j in child],remove)
    nodes=list(leaves)
    def optimize(i,want):
        axes,mask,child,_=old[i]
        if not child:
            return combine(nodes,[i],axes-want) if axes-want else i
        if len(child)==1:return optimize(child[0],want)
        a,b=child
        x=old[a][0];y=old[b][0]
        left=optimize(a,x&(want|y));right=optimize(b,y&(want|x))
        cut=sorted((x&y)-want)
        j=combine(nodes,[left,right],cut[:4])
        for start in range(4,len(cut),4):j=combine(nodes,[j],cut[start:start+4])
        return j
    end=optimize(where[len(sc)-1],set(range(n,m)))
    require(end==len(nodes)-1 and nodes[end][0]==set(range(n,m)))
    return nodes,out
def stats(record):
    nodes,out=dag(record)
    k=record[3].bit_count()
    depth=0
    uses=Counter()
    sums=[]
    parent={}
    erased=[]
    scores=[0]*k
    for i,(axis,pin,child,s)in enumerate(nodes):
        require(len(axis)<=24)
        if not child:depth+=1;sums.append(0);continue
        a=set().union(*(nodes[j][0]for j in child))
        for j in child:parent[j]=i
        uses.update(child)
        er=a-axis;erased.extend(er)
        require(len(er)<=4)
        depth+=(1<<len(er))-1
        sums.append(len(er))
        for j in bits(pin):scores[j]+=1<<len(axis)
    require(sorted(erased)==list(range(len(record[0])-18)))
    require(depth<=3600 and uses==Counter(range(len(nodes)-1)))
    pins=sorted(range(k),key=scores.__getitem__)
    varying=((1<<k)-1)^(1<<pins[-1])
    saved={j for j in parent if (nodes[j][1]^nodes[parent[j]][1])&varying and nodes[j][2]}
    total=0;nr=0;retain=0
    for j,(axis,pin,child,s)in enumerate(nodes):
        if not child:continue
        z=j
        while z not in saved and z in parent:z=parent[z]
        times=1+sum(1<<(k-r-2)for r,i in enumerate(pins[:-1])if nodes[z][1]>>i&1)
        total+=times*(1<<(len(axis)+sums[j]))
        nr+=times
        if j in saved:retain+=8<<len(axis)
    return nodes,out,pins,saved,(depth,len(nodes),total,nr,retain,max(8<<len(x[0])for x in nodes))
if __name__=='__main__':
    for i,r in enumerate(graphs):
        *_,s=stats(r);print(i,s,flush=True)
