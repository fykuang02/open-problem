"""Check the initial configurations from all predeclared streams in modular arithmetic."""
from support import *
for t in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[t]='1'
import numpy as np
import sys
SOURCE=Path(os.environ.get('H9_SAMPLER',Path(__file__).resolve().parents[1]/'h9vmc'))
sys.path.insert(0,str(SOURCE))
from model import load

def stream(level,j):
    for i in range(32):
        yield [30312030,level*100+j,i],1
    if level==2:
        for r in range(2):
            yield [30312030,9100+100*j+r],5
            for l in range(3):
                for i in range(16):
                    yield [30312030,20000+1000*r+100*l+j,i],1
def detcheck(F,u,d):
    a=F[np.ix_(u,d)].copy()
    out=1
    for i in range(K):
        if a[i,i]==0:
            h=next(j for j in range(i+1,K) if a[j,i])
            a[[h,i]]=a[[i,h]]
            out=-out
        v=int(a[i,i])
        out=out*v%P
        # Entries < P, two factors at a time. Signed 64-bit is ample.
        c=(a[i+1:,i]*pow(v,-1,P))%P
        a[i+1:,i+1:]-=c[:,None]*a[i,i+1:]
        a[i+1:,i+1:]%=P
    require(out,'singular start')
    return out
if __name__=='__main__':
    print('numpy',np.__version__,'modulus',P)
    codes=set()
    total=0
    for tag in SHA:
        lev=int(tag[1]); b=tag[3:];j=['Stripe','dBCS','Coex'].index(b)
        dec,flt,*_=model(tag)
        require(np.array_equal(load(b,lev).F,np.array(flt).reshape(V,V)),'rounding')
        matrices=[np.array([v%P for v in dec],dtype=np.int64).reshape(V,V),
                  np.array([scaled(v,BIN)%P for v in flt],dtype=np.int64).reshape(V,V)]
        res=[1,1]
        count=0
        for entropy,workers in stream(lev,j):
            rng=np.random.default_rng(np.random.SeedSequence(entropy))
            code=int(rng.integers(2**31))
            require(code not in codes,('duplicate proposal seed',entropy))
            codes.add(code)
            for _ in range(workers):
                u,d=(rng.choice(V,size=K,replace=False) for _ in range(2))
                for k,M in enumerate(matrices):res[k]=res[k]*detcheck(M,u,d)%P
                count+=1
        total+=count
        print(tag,count,'starts, determinant products mod P decimal, binary64',*res,flush=True)
    require(total==510 and len(codes)==486,'coverage')
    print('verified',total,'starts in each reading,',len(codes),'distinct proposal seeds before deliberate pairing')
