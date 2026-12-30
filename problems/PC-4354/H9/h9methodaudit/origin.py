"""Translations and starts on the archived pairing tables. No Monte Carlo updates."""
from pathlib import Path
import os, sys
for t in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[t]='1'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'vmcaudit'))
from support import SHA,V,K,DEC,BIN,P,scaled,model,require,determinant
from starts import detcheck
import numpy as np
def stream(level,j):
    for i in range(32):
        yield 'frozen',[30312030,100*level+j,i]
    for i in range(96):
        yield 'replication',[30312030,40000+100*level+j,i]
    if level==2:
        for r in range(2):
            yield 'training',[30312030,9100+100*j+r]
            for l in range(3):
                for i in range(16):
                    yield 'validation',[30312030,20000+1000*r+100*l+j,i]
                    yield 'ablation',[30312030,50000+1000*r+100*l+j,i]
def translation(z,unit):
    # (x,y) maps to 16*x+y. Compare simultaneous shifts in both matrix indices.
    x=np.arange(V).reshape(16,16)
    indicators=[]
    for a in (0,1):
        idx=np.roll(x,-1,a).ravel().tolist()
        delta=max(abs(z[V*idx[i]+idx[j]]-z[V*i+j]) for i in range(V) for j in range(V))
        plus=max(abs(z[V*idx[i]+idx[j]]+z[V*i+j]) for i in range(V) for j in range(V))
        require(plus>0,'negative phase')
        indicators.append(delta*10**12//unit)
        if delta: require(indicators[-1]>0,'precision')
    return indicators
if __name__=='__main__':
    codes=set()
    total=0
    for tag in SHA:
        level=int(tag[1]);j=['Stripe','dBCS','Coex'].index(tag[3:])
        d,f,*_=model(tag)
        b=[scaled(x,BIN) for x in f]
        for reading,z,unit in (('decimal',d,DEC**2),('binary64',b,BIN)):
            if j==1:
                det=determinant(z)
                require(det!=0,'singular')
                delta=translation(z,unit)
                require((level==1 and delta==[0,0]) or (level==2 and min(delta)>0),'translated values')
                print(tag,reading,'full det mod P',det,'floor(1e12 max abs differences)',*delta,flush=True)
        mats=[np.array([q%P for q in z],np.int64).reshape(V,V) for z in (d,b)]
        prod=[1,1];n=0
        for kind,s in stream(level,j):
            rng=np.random.default_rng(np.random.SeedSequence(s))
            val=int(rng.integers(2**31))
            require(val not in codes,('collision',kind,s,val))
            codes.add(val)
            if kind in ('ablation','replication'):
                u,v=(rng.choice(V,size=K,replace=False) for _ in range(2))
                for i,x in enumerate(mats):prod[i]=prod[i]*detcheck(x,u,v)%P
                n+=1
        require(n==96*level and min(prod)>0,'initial minors')
        total+=n
        print(tag,n,'additional starts, product of minors mod',P,'decimal and binary64',*prod,flush=True)
    require(len(codes)==1350 and total==864,'count')
    print('distinct proposal seeds',len(codes),'additional start checks per reading',total)
