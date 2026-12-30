"""Optional exact acceleration for closely related signed graphs.

No changes to the contraction order, arithmetic or comparison allowances.
Each pinned configuration uses the same state of a subtree whenever all
its edge signs agree. Global reversal is applied only to physical spins.
"""
from pathlib import Path
import sys,time,json,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parent))
from contract import graphs,make_plan,bits,pair,single,require,np,d,u,test
from graphs import edges
from collections import Counter,defaultdict
def families():
    grouped=defaultdict(list)
    for i,(sites,neg,keep,pin,perm,skip,R,tests)in enumerate(graphs):
        grouped[tuple(map(tuple,sites)),keep,pin,tuple(perm),skip,R].append(i)
    return list(grouped.values())
def plan(ids,nodes,pins,saved,mb,direct=False):
    signs=[[s for _,_,s in edges(graphs[j])[2]]for j in ids]
    tags=[]
    distinct=[]
    parent={}
    costs=[]
    for j,(ax,mask,child,s)in enumerate(nodes):
        for k in child:parent[k]=j
        if not child:
            signature=[v[j]for v in signs]
            costs.append(0)
        else:
            signature=[tuple(tags[k][i]for k in child)for i in range(len(ids))]
            names={v:r for r,v in enumerate(sorted(set(signature)))}
            signature=[names[v]for v in signature]
            costs.append(1<<len(set().union(*(nodes[k][0]for k in child))))
        tags.append(signature)
        distinct.append(len(set(signature)))
    require(distinct[-1]==len(ids))
    retain=set(saved)
    for i,p in parent.items():
        if nodes[i][2]and distinct[i]<distinct[p]:retain.add(i)
    root=len(nodes)-1
    merit=Counter()
    total=0
    for i,(_,mask,child,_)in enumerate(nodes):
        if not child:continue
        j=i
        while j!=root and j not in retain:j=parent[j]
        merit[j]+=costs[i]*distinct[i]
        total+=costs[i]*distinct[i]
    room=mb*10**6
    memory=sum((8<<len(nodes[j][0]))*distinct[j]for j in retain)
    options=[]
    expected=0
    for j,c in merit.items():
        mask=nodes[j][1]
        states=1<<max(0,mask.bit_count()-1)
        if direct:states=1<<(mask&~(1<<pins[-1])).bit_count()
        visits=1+sum(1<<(len(pins)-r-2)for r,k in enumerate(pins[:-1])if mask>>k&1)
        expected+=visits*c
        if j not in retain or states>=visits or states<2:continue
        extra=(states-1)*(8<<len(nodes[j][0]))*distinct[j]
        profit=(visits-states)*c
        options.append((profit/extra,extra,profit,j))
    full=set()
    for _,extra,profit,j in sorted(options,reverse=True):
        if memory+extra<=room:
            full.add(j)
            memory+=extra
            expected-=profit
    return tags,retain,full,memory,expected
def run(ids,params):
    t0=time.perf_counter()
    rec=graphs[ids[0]]
    nodes,out,pins,saved,info,arr=make_plan(rec)
    direct=params.get('direct',False)
    tags,retain,full,mem,estimate=plan(ids,nodes,pins,saved,params['mb'],direct)
    print('plans',ids,'unbatched',info[2]*len(ids),'batched bound',estimate,'memo bytes',mem,flush=True)
    if params['estimate']:return
    keys={}
    counts=[0]*len(nodes)
    def get(j,batch,word):
        ax,mask,child,_=nodes[j]
        z=word&mask
        c=tags[j][batch]
        if not child:return arr[j][(z.bit_count()+c)&1]
        if j in retain:
            key=j,c,(z if direct else min(z,z^mask)) if j in full else 0
            if key in keys:
                old,value=keys[key]
                if z==old:return value
                if not direct and z^old==mask:return value[::-1]
                del keys[key],value
        a=get(child[0],batch,word)
        if len(child)==1:v=single(a,*arr[j])
        else:v=pair(a,get(child[1],batch,word),*arr[j])
        counts[j]+=1
        if j in retain:keys[key]=z,v
        return v
    n=1<<(len(pins)-1)
    order=[sum(1<<b for a,b in enumerate(pins)if (i^(i>>1))>>a&1)for i in range(n)]
    pieces=[bytearray()for _ in ids]
    for i,word in enumerate(order):
        for j,k in enumerate(ids):
            v=get(len(nodes)-1,j,word)
            require(len(v)*n==1<<17 and v.max()<(u(2500)<<u(52)))
            pieces[j].extend(v.astype('<u8',copy=False).tobytes())
        if i==0 or (i+1)%32==0:print(i+1,n,round(time.perf_counter()-t0,2),flush=True)
    calls=sum(counts[i]<<len(set().union(*(nodes[k][0]for k in child)))for i,(_,_,child,_)in enumerate(nodes)if child)
    for blob,k in zip(pieces,ids):
        h=hashlib.sha256(blob).hexdigest()
        meta=dict(order=out,pins=order,info=list(info),done=n,sha256=h)
        f=d/f'graph-{k:02d}.bin'
        if params['write']and not f.exists()and not f.with_suffix('.json').exists():
            with f.open('xb')as stream:stream.write(blob)
            with f.with_suffix('.json').open('x')as stream:stream.write(json.dumps(meta))
        require(blob==f.read_bytes()and json.loads(f.with_suffix('.json').read_bytes())==meta)
        print('same',k,h,flush=True)
    print('calls',calls,'wall',round(time.perf_counter()-t0,2),flush=True)
if __name__=='__main__':
    opts={'mb':130,'estimate':'--estimate'in sys.argv,'write':'--write'in sys.argv,'direct':'--direct'in sys.argv}
    if opts['direct']:
        d=d.with_name('direct-order')
        d.mkdir(exist_ok=True)
    if not opts['estimate']:test()
    for ids in families():
        if '--resume'in sys.argv and all((d/f'graph-{k:02d}.json').exists()for k in ids):continue
        if '--all'in sys.argv or str(ids[0])in sys.argv:run(ids,opts)
