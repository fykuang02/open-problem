"""Convert our independently computed graph masses to odd signed penalties."""
import os
for var in ('OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[var]='1'
import sys,json,hashlib,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from graphs import graphs,stats
from verify import P,require,root,orbit,N,words,sign,walsh,R
d=root/'dyadic'
scale=1<<60
allow=1<<21
delta=R(3600,1<<52)
require(2*delta/(1-delta)+R(1,scale)<R(allow,scale))

def graph_values(index):
    rec=graphs[index]
    _,order,perm,_,info=stats(rec)
    require(rec[6]<P and sorted(order)==list(range(18)))
    v=d/f'graph-{index:02d}.json'
    data=json.loads(v.read_text())
    q=len(perm)
    n=1<<(q-1)
    require(data['done']==n and data['info']==list(info) and data['order']==order)
    require(data['pins']==[sum(1<<b for a,b in enumerate(perm)if (i^(i>>1))>>a&1)for i in range(n)])
    blob=v.with_suffix('.bin').read_bytes()
    require(len(blob)==(N//2)*8 and hashlib.sha256(blob).hexdigest()==data['sha256'])
    order_words=np.zeros(N//2,dtype=np.int32)
    w=words[:N//2]+(np.repeat(data['pins'],N>>q).astype(np.int32)-(words[:N//2]>>(18-q)))*(N>>q)
    require(w.min()==0 and w.max()<N)
    for k,j in enumerate(order):
        order_words+=((w>>k)&1)<<j
    loc=np.concatenate((order_words,N-1-order_words))
    require(np.array_equal(np.sort(loc),words))
    def decode(z):
        x=int(z)
        require(x>>52<2500)
        return ((1<<52)+(x%(1<<52)))<<(x>>52)
    values=np.empty(N,dtype=object)
    values[order_words]=[decode(a)for a in np.frombuffer(blob,dtype='<u8')]
    values[N-1-order_words]=values[order_words]
    m=walsh(values)
    require(m[0]>0 and max(abs(m))==m[0] and max(abs(m[sign<0]))==0)
    t=((scale*m)//m[0]).astype(np.int64)
    require(t[0]==scale)
    return t,data['sha256']

def penalty(index,order,starts):
    moments,h=graph_values(index)
    ans=np.zeros(len(starts),dtype=object)
    for a,q,v,w in graphs[index][7]:
        require(0<a<N and sign[a]<0 and q==N-1 and 0<=v<=q and w>0)
        mask=order^a
        z=moments[mask]*sign[v&mask]+(mask!=0).astype(np.int64)*allow
        # Signed limb totals fit since each orbit has at most 48 terms.
        hi=np.add.reduceat(z>>30,starts)
        lo=np.add.reduceat(z% (1<<30),starts)
        ans+=w*(hi.astype(object)*(1<<30)+lo)
    return {'graph':index,'mass_sha256':h,'orbit_sum':list(map(int,ans))}

def run(indices):
    reps,ix,size=orbit()
    odd=words[sign<0]
    order=odd[np.argsort(ix[odd])]
    labels,starts,count=np.unique(ix[order],return_index=True,return_counts=True)
    require(np.array_equal(count,size[labels])and max(count)<=48 and len(count)==3220)
    require(np.array_equal(reps[labels],reps[sign[reps]<0]))
    for index in indices:
        now=time.perf_counter()
        data=penalty(index,order,starts)
        result=d/f'penalty-{index:02d}.json'
        t=result.with_suffix('.tmp')
        t.write_text(json.dumps(data))
        t.replace(result)
        print(index,round(time.perf_counter()-now,2),data['mass_sha256'],flush=True)
if __name__=='__main__':
    run(range(27)if '--all'in sys.argv else map(int,sys.argv[1:]))
