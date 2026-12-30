"""Independent reconstruction and start-degree checks for the new pure-arm protocol."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from origin import *
from support import read
from decimal import Decimal
from pure import initial
def make(tag):
    m=read(Path(os.environ.get('HUANG9_DATA',Path(__file__).resolve().parents[1]/'huang/data'))/'models'/('model_16x16_'+tag+'.txt'), SHA[tag][0])
    require(m[10:12]==['1','0'] and all(not Decimal(t) for t in m[12:12+V*V]),'single basis')
    f=m[12+V*V:12+2*V*V]
    dec=[scaled(Decimal(t),DEC) for t in f]
    flt=[float(t) for t in f]
    if tag=='L1_dBCS':
        dec=[dec[i*V+j]+dec[j*V+i] for i in range(V) for j in range(V)]
        flt=[(flt[i*V+j]+flt[j*V+i])*0.5 for i in range(V) for j in range(V)]
    m=initial(tag[3:])
    require(np.array_equal(m.F,np.array(flt).reshape(V,V)),'basis matrix')
    require(not m.W.any() and not m.h[:,:3].any() and (m.h[:,3]==-1.4).all(),'common Jastrow')
    return dec,[scaled(x,BIN) for x in flt]
def seeds(j):
    for r in range(2):
        yield [30312030,81000+100*j+r],5
        for l in range(5):
            for i in range(16):
                yield [30312030,90000+1000*r+100*l+j,i],1
if __name__=='__main__':
    codes={int(np.random.default_rng(np.random.SeedSequence(s)).integers(2**31))
          for l in (1,2) for j in range(3) for _,s in stream(l,j)}
    require(len(codes)==1350,'original seeds')
    total=0
    for j,b in enumerate(('Stripe','dBCS','Coex')):
        tag='L1_'+b
        dec,bin64=make(tag)
        for reading,z,unit in [('decimal',dec,DEC*(2 if j==1 else 1)),('binary64',bin64,BIN)]:
            require(min(map(abs,z))>0,'zero entry')
            d=determinant(z)
            require(d!=0,'rank')
            if j==1:
                require(translation(z,unit)==[0,0],'nonuniform')
                require(all(z[V*i+k]==z[V*k+i] for i in range(V) for k in range(i)),'antisymmetric part')
            print(b,reading,'full rank mod',P,'scaled det',d,flush=True)
        mats=[np.array([q%P for q in z],np.int64).reshape(V,V) for z in (dec,bin64)]
        n=0; prod=[1,1]
        for s,w in seeds(j):
            rng=np.random.default_rng(np.random.SeedSequence(s))
            val=int(rng.integers(2**31))
            require(val not in codes,'proposal seed collision')
            codes.add(val)
            for _ in range(w):
                u,v=(rng.choice(V,size=K,replace=False) for _ in range(2))
                for i,x in enumerate(mats):prod[i]=prod[i]*detcheck(x,u,v)%P
                n+=1
        require(n==170 and min(prod)>0,'minors')
        print(b,n,'planned starts, product of minors mod',P,'decimal and binary64',*prod,flush=True)
        total+=n
    require(len(codes)==1836 and total==510,'count')
    print('distinct seeds including earlier runs',len(codes),'planned pure starts per reading',total)
