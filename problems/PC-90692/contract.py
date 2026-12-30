"""Single-thread integer graph replay. Each checkpoint contains a complete group of pin choices."""
import os
for var in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[var]='1'
from pathlib import Path
import sys,time,json,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parent))
from graphs import stats,graphs,root,require,bits
from numba import njit
import numpy as np
from numpy import uint64 as u
d=root/'dyadic';d.mkdir(exist_ok=True)
mask=u((1<<26)-1)
one=u(1<<52)
mantmask=u((1<<52)-1)
high=u((1<<64)-(1<<52))
@njit(inline='always')
def mul(a,b):
    x=(a&mantmask)+one
    y=(b&mantmask)+one
    xl=x&mask
    yl=y&mask
    xh=x>>u(26)
    yh=y>>u(26)
    cross=xh*yl+yh*xl
    lower=((cross&mask)<<u(26))+xl*yl
    p=xh*yh+(cross>>u(26))+(lower>>u(52))
    base=(a&high)+(b&high)
    return base+((p>>u(1)) if p>=u(1<<53) else p-one)
@njit(inline='always')
def add(a,b):
    if a<b:a,b=b,a
    t=min(u(63),(a>>u(52))-(b>>u(52)))
    p=(a&mantmask)+one+(((b&mantmask)+one)>>t)
    return (a&high)+((p>>u(1)) if p>=u(1<<53) else p-one)
@njit
def gate(a,b):return mul(a,b),add(a,b)
@njit
def pair(x,y,c0,c1,s0,s1,t0,t1):
    out=np.empty(len(c0)*len(s0),dtype=np.uint64)
    i=0
    for j in range(len(s0)):
        a=s0[j];b=s1[j]
        for k in range(len(c0)):
            m=a+c0[k];n=b+c1[k]
            z=mul(x[m],y[n])
            for l in range(1,len(t0)):
                z=add(z,mul(x[m+t0[l]],y[n+t1[l]]))
            out[i]=z
            i+=1
    return out
@njit
def single(x,c0,c1,s0,s1,t0,t1):
    out=np.empty(len(c0)*len(s0),dtype=np.uint64)
    i=0
    for j in range(len(s0)):
        a=s0[j]
        for k in range(len(c0)):
            m=a+c0[k]
            z=x[m]
            for l in range(1,len(t0)):
                z=add(z,x[m+t0[l]])
            out[i]=z
            i+=1
    return out
def test():
    def value(n):return ((n%(1<<52))+(1<<52))<<(n>>52)
    def word(v):
        e=v.bit_length()-53
        return (e<<52)+(v>>e)-(1<<52)
    vals=[(j<<52)+k for j in (0,1,12,37,51,52,175,1900)for k in (0,1,2**26-1,3**31,2**52-2,2**52-1)]
    for a in vals:
        for b in vals:
            x=value(a);y=value(b)
            require(gate(u(a),u(b))==(word((x*y)>>52),word(x+y)))
    print('gate pairs',len(vals)**2,flush=True)
def offsets(out,p):
    r=np.zeros(1<<len(out),dtype=np.int32)
    for j,v in enumerate(out):
        t=(1<<p.index(v)) if v in p else 0
        r[1<<j:2<<j]=r[:1<<j]+t
    return r
def make_plan(rec):
    nodes,out,pins,saved,info=stats(rec)
    arr=[]
    R=rec[6]
    for i,(ax,key,child,s)in enumerate(nodes):
        if not child:
            x=np.array([((R<<12)-(1<<52)) if v.bit_count()%2==0 else 0 for v in range(1<<len(ax))],dtype=np.uint64)
            arr.append((x,np.where(x>0,u(0),u((R<<12)-(1<<52)))))
        else:
            sets=[nodes[j][0]for j in child]
            cut=sorted(set.union(*sets)-ax)
            if len(sets)==1:sets.append(set())
            v=sorted(ax)
            data=tuple(offsets(y,sorted(x))for y in (v[:9],v[9:],cut)for x in sets)
            for j,x in enumerate(sets):
                require(sum(int(t[-1])for t in data[j::2])==(1<<len(x))-1)
            arr.append(data)
    return nodes,out,pins,saved,info,arr
def outputs(index,pilot=False):
    t0=time.perf_counter()
    rec=graphs[index]
    nodes,out,pins,saved,info,arr=make_plan(rec)
    print('plan',index,info,flush=True)
    n=1<<(len(pins)-1)
    pinword=[0]
    for i in range(1,n):
        pinword.append(pinword[-1]^(1<<pins[(i&-i).bit_length()-1]))
    length=1<<(18-len(pins))
    dst=d/f'graph-{index:02d}.bin'
    prog=d/f'graph-{index:02d}.json'
    limit=min(2,n) if pilot else n
    first=0
    if not pilot and prog.exists():
        data=json.loads(prog.read_text())
        first=data['done']
        require(data['order']==out and data['pins']==pinword and data['info']==list(info))
        require(dst.stat().st_size==length*first*8 and hashlib.sha256(dst.read_bytes()).hexdigest()==data['sha256'])
    cache={}
    def evaluate(i,word):
        ax,key,ch,s=nodes[i]
        x=word&key
        if not ch:return arr[i][(x.bit_count()+s)&1]
        if i in cache:
            previous,value=cache[i]
            if x==previous:return value
            if (previous^x)==key:
                return value[::-1]
            del cache[i],value
        a=evaluate(ch[0],word)
        if len(ch)==2:
            v=pair(a,evaluate(ch[1],word),*arr[i])
        else:v=single(a,*arr[i])
        if i in saved:cache[i]=x,v
        return v
    for t in range(first,limit):
        v=evaluate(len(nodes)-1,pinword[t])
        require(len(v)==length and v.max()<(u(2500)<<u(52)))
        dt=time.perf_counter()-t0
        if t==first or (t+1)%16==0 or t+1==limit:
            print('graph',index,'rows',t+1,'/',n,'time',round(dt,2),flush=True)
        if not pilot:
            previous=dst.read_bytes() if t else b''
            blob=previous+v.astype('<u8',copy=False).tobytes()
            require(len(blob)==(t+1)*length*8)
            state=dict(order=out,pins=pinword,info=info,done=t+1,sha256=hashlib.sha256(blob).hexdigest())
            f=dst.with_suffix('.tmp')
            f.write_bytes(blob)
            f.replace(dst)
            f.write_text(json.dumps(state))
            f.replace(prog)
    if not pilot:print('done',index,hashlib.sha256(dst.read_bytes()).hexdigest(),round(time.perf_counter()-t0,2),flush=True)
if __name__=='__main__':
    test()
    for i in (range(27)if '--all' in sys.argv else map(int,[c for c in sys.argv[1:]if c.isdigit()])):
        outputs(i,'--pilot'in sys.argv)
