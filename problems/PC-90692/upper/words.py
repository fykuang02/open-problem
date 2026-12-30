"""One fixed dyadic Walsh evaluation per shell orbit. No floating point controls acceptance."""
from pathlib import Path
import sys,os,json,time,tempfile
os.environ['NUMBA_NUM_THREADS']='1'
sys.path.insert(0,str(Path(__file__).resolve().parent))
from blocks import orbits,representatives,move,energies,root,I,S,W,np,require
from local import deficit,weights
from coeff import norms,Counter,r0,R
from window import scales
from numba import njit
B=44
unit=1<<B
s=10**18
def permutation(words,bits):
    return move(np.asarray(words,dtype=np.int32),bits)
def coeffs(data,r,extra=None):
    origin,den,_,charge=json.loads((root/'window.json').read_bytes())
    ok=len(origin)
    terms=Counter()
    masks=np.array([k for k,v in origin],dtype=np.int32)
    for g in orbits(W):
        for m,(_,v)in zip(permutation(masks,g),origin):terms[int(m)]+=v
    total={m:R(t,8*den)for m,t in terms.items()if t}
    c,error=deficit(r,data)
    if extra:c.update(extra)
    for k,v in c.items():total[k]=total.get(k,0)+v
    out={k:(v*unit+R(1,2))//1 for k,v in total.items()}
    error+=R(len(total),2*unit)
    require(all(0<=m<1<<30 and m.bit_count()%2==0 for m in out))
    bound=sum(map(abs,out.values()))
    require(bound<1<<63)
    masks=np.asarray(list(out),dtype=np.int32)
    for g in orbits(W):
        require(all(out.get(int(i),0)==n for i,n in zip(permutation(masks,g),out.values())))
    print('window terms before / after averaging',ok,len(out),'l1',float(R(bound,unit)),'round and table loss',float(error),flush=True)
    return out,R(charge)+error
@njit
def walsh(x):
    h=1
    while h<len(x):
        for j in range(0,len(x),2*h):
            for k in range(j,j+h):
                u=x[k];v=x[k+h]
                x[k]=u+v;x[k+h]=u-v
        h*=2
def inverse(p):
    inv=[0]*len(p)
    for i,z in enumerate(p):inv[z.bit_length()-1]=1<<i
    return inv
def shell(f,terms,reps):
    maps=[]
    for g in orbits(W):
        a=permutation(np.arange(256),g[:8])
        b=inverse([i>>8 for i in g[8:]])
        require(b[-1]==1<<21)
        maps.append((a,move(reps,b)))
    grouped=[Counter()for _ in range(256)]
    for k,v in terms.items():
        grouped[k&255][k>>8]+=v
    seen=set();tables=0
    w=np.zeros(1<<21,dtype=np.int64)
    for t in range(256):
        if t in seen:continue
        w.fill(0)
        for q,z in grouped[t].items():
            # For fixed core parity, two masks differing only at the last
            # shell site cannot both be nonzero in an even polynomial.
            j=q&((1<<21)-1)
            require(w[j]==0)
            w[j]=z
        if grouped[t]:
            walsh(w);tables+=1
        for a,b in maps:
            j=int(a[t])
            if j in seen:continue
            f.seek(j*len(reps)*8)
            out=w[b]
            require(f.write(out.tobytes())==len(reps)*8)
            seen.add(j)
    require(len(seen)==256)
    f.flush()
    print('core orbits with nonzero terms',tables,'spool MB',f.seek(0,2)/10**6,flush=True)
@njit
def grouped(values,words,base,nbr):
    n=len(words)
    counts=np.zeros((n,42),dtype=np.int64)
    low=np.zeros_like(counts);high=np.zeros_like(counts)
    for i in range(n):
        w=words[i];a=values[i]
        walsh(a)
        h=base.copy()
        for j in range(8):
            same=nbr[j]&~w
            other=nbr[j]&w
            u=0;v=0
            while same:
                same&=same-1;u+=1
            while other:
                other&=other-1;v+=1
            for k in range(256):
                h[k]+=v if (k>>j)&1 else u
        for k in range(256):
            e=h[k]
            if e<0 or e>41:raise ArithmeticError('energy range')
            counts[i,e]+=1
            low[i,e]+=a[k]&((1<<30)-1)
            high[i,e]+=a[k]>>30
    return counts,low,high
def forms(f,tabs,r,cost,step=2048):
    reps,y,t0,t1,n=tabs
    base,nbr=energies()
    p=r.numerator;q=r.denominator
    powers=[p**j*q**(41-j)for j in range(42)]
    best=None
    count=0
    out=[]
    factor=1<<(B-23)
    for i in range(0,len(reps),step):
        size=min(step,len(reps)-i)
        vals=np.empty((256,size),dtype=np.int64)
        for j in range(256):
            f.seek((j*len(reps)+i)*8)
            vals[j]=np.frombuffer(f.read(size*8),dtype=np.int64)
        co,lo,hi=grouped(vals.T.copy(),reps[i:i+size],base,nbr)
        require(np.all(co.sum(axis=1)==256))
        for j,(a,b,c)in enumerate(zip(co.tolist(),lo.tolist(),hi.tolist()),start=i):
            V=0;Y=0
            for u,v,t,d in zip(a,b,c,powers):
                if u:V+=u*d;Y+=(v+(t<<30))*d
            k=int(n[j])
            block=int(y[j])*6*powers[0]+int(t0[j])*powers[k]+int(t1[j])*powers[5-k]
            m=(3*Y-factor*block)*s//(3*unit*V)
            out.append(m)
            if best is None or m<best:best=m;word=int(reps[j])
            count+=1
    require(count==271632)
    margin=R(best,s)-cost
    print('words',count,'least margin x 10^18 floor',margin*s//1,'at',word,flush=True)
    return margin,word,out
def load():
    with np.load(root/'blocks.npz',allow_pickle=False)as f:
        tabs=[f[k].copy()for k in ('reps','y','t0','t1','n')]
    require(np.array_equal(tabs[0],representatives()))
    return tabs
def trial(r,tables,tabs,extra=None):
    print('r',r,flush=True)
    t=time.perf_counter()
    terms,cost=coeffs(tables,r,extra)
    print('coefficients seconds',round(time.perf_counter()-t,3),flush=True)
    with tempfile.TemporaryFile(dir=root)as f:
        shell(f,terms,tabs[0])
        print('shell elapsed',round(time.perf_counter()-t,3),flush=True)
        m,w,vs=forms(f,tabs,r,cost)
    print('total seconds',round(time.perf_counter()-t,3),flush=True)
    return m,w,vs,cost
if __name__=='__main__':
    t=norms()[1];tabs=load()
    for x in sys.argv[1:]or ['0']:
        d=R(x)
        m,w,_,_=trial(r0-d,t,tabs)
        if not d:
            require(R(7512,10**8)<m<R(7514,10**8))
            require(w==914221)
