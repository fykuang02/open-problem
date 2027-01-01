"""An integer change of representative after translation averaging."""
from algebra import *
from itertools import product
@lru_cache(maxsize=90000)
def translated(p,a,b):
    def change(i):
        x,y=sites[i>>1]
        return mode(i&1,x-a,y-b)
    return sortmode(map(change,indices(p)))
def origin(x,n):
    a,r=divmod(x,n)
    if 2*r==n:return a,a+1
    return (a+int(2*r>n),)
def avg(p,q):
    if p==q==0:return (0,0),1
    X=Y=0
    for i in chain(indices(p),indices(q)):
        x,y=sites[i>>1];X+=x;Y+=y
    n=p.bit_count()*2
    best=None;sign=0
    for a,b in product(origin(X,n),origin(Y,n)):
        u,c=translated(p,a,b);v,d=translated(q,a,b)
        w,r=canonical(u,v)
        sg=r*c*d
        if best is None or w<best:best=w;sign=sg
        elif w==best and sg!=sign:sign=0
    return best,sign
def basics():
    hop=canonical(1,1<<mode(0,1,0))
    req(hop[1]==1)
    return [(0,0),(1,1),(3,3),hop[0]]
def build_avg(t):
    base=json.loads(words(t).read_bytes())
    req(base[0]==[0,0])
    refs={x:i for i,x in enumerate(basics())}
    ti=[];s=[];diag=[];doubles=[];tid=[];tidd=[]
    def haspair(p):
        return bool(p&(p>>1)&((1<<900)-1)//3)
    def flags(p,q):
        return int(haspair(p))+int(haspair(q))
    for p,q in base:
        x,w=avg(p,q)
        ti.append(refs.setdefault(x,len(refs)))
        s.append(w)
        diag.append(int(p==q))
        doubles.append(flags(p,q))
    for p,q in refs:
        tid.append(int(p==q))
        tidd.append(flags(p,q))
    np.savez(here/('trans_'+t+'.npz'),id=np.array(ti),sign=np.array(s),diag=np.array(diag),double=np.array(doubles),tid=np.array(tid),tidd=np.array(tidd))
    print(t,len(base),len(refs),datetime.now(),flush=True)
if __name__=='__main__':
    for t in sys.argv[1:]:build_avg(t)
