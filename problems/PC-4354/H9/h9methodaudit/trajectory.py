"""Compare every legal proposal with a fresh determinant, preserving the original stream."""
import sys,math,json,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from locate import *
from pure import HOME,MODES,LEVELS,NAMES,state
from numba import _helperlib as rng_api
import numba as nb
from first import jit,nocache
nb.njit=nocache
try:
    import warm
finally:
    nb.njit=jit
def mt():
    i,x=rng_api.rnd_get_state(rng_api.rnd_get_np_state_ptr())
    return 'MT19937',np.array(x,np.uint32),i,0,0.
def clone():
    rng=np.random.RandomState(0)
    rng.set_state(mt())
    return rng
def same(rng):
    a,b=mt(),rng.get_state()
    return a[2]==b[2] and np.array_equal(a[1],b[1])
@nb.njit(cache=False)
def border(F,pos,M,i,j,a,b,tmp):
    n=pos.shape[1]
    tmp[:]=0.
    for k in range(n):
        f=F[j,pos[1,k]]
        for m in range(n):tmp[m]+=f*M[k,m]
    ru=tmp[a];e=F[j,i]
    for k in range(n):e-=tmp[k]*F[pos[0,k],i]
    return ru,ru*kernel.row(F,pos,M,1,b,i)+e*M[b,a]
def reverse_score(m,p,train):
    # Sort both index sets and transpose. This changes the numerical LU pathway.
    u,d=np.sort(p,axis=1)
    det=np.linalg.slogdet(m.F.T[np.ix_(d,u)])[1]
    require(np.isfinite(det),'singular proposal')
    if train:
        return det-1.4*np.count_nonzero(np.isin(u,d))
    s=np.zeros(256,np.int64);s[u]+=1;s[d]+=2
    return det+m.log_j(s)
def reference(c,g,dense,train):
    # This audit instrumentation reproduces the update algorithm separately
    # and must agree with the production path at every sweep boundary.
    m=c.m;F=m.F;W=m.W;s=c.s;field=c.field;pos=c.pos;inv=c.inv
    tmp=np.empty(112)
    tests=0;counts=[0,0,0];worst=0.;margin=np.inf
    v=reverse_score(m,pos,train)
    old=warm.magnitude(F,pos) if dense else 0.
    for z in range(304):
        if z<240:
            spin=g.randint(2);sig=spin+1
            a=g.randint(112);i=pos[spin,a]
            j=near[i,g.randint(4)] if z<224 else g.randint(256)
            if j in pos[spin]:continue
            q=pos.copy();q[spin,a]=j
            dj=kernel.dj(W,s,field,i,j,sig)
            if not dense:r=kernel.row(F,pos,inv,spin,a,j)
        else:
            i=g.randint(256);j=near[i,g.randint(4)] if z<272 else g.randint(256)
            if i in pos[1]:i,j=j,i
            if i not in pos[0] or j not in pos[1] or i in pos[1] or j in pos[0]:continue
            a=np.flatnonzero(pos[0]==i)[0];b=np.flatnonzero(pos[1]==j)[0]
            q=pos.copy();q[0,a]=j;q[1,b]=i;counts[1]+=1
            dj=kernel.dj2(W,s,field,i,j,j,i)
            if not dense:ru,r=border(F,pos,inv,i,j,a,b,tmp)
        if dense:
            new=warm.magnitude(F,q);delta=new-old
        else:
            require(r!=0 and np.isfinite(r),'zero or nonfinite proposed ratio')
            delta=math.log(abs(r))
        u=math.log(g.random_sample())
        cand=reverse_score(m,q,train)
        test=2*(delta+dj)-u
        actual=2*(cand-v)-u
        tests+=1;worst=max(worst,abs(test-actual));margin=min(margin,abs(actual))
        require((test>0)==(actual>0),('decision',z,i,j,test,actual))
        if test<=0:continue
        v=cand
        if dense:
            old=new;pos[:]=q
        if z<240:
            if not dense:kernel.accept_det(F,pos,inv,spin,a,j,r,tmp)
            kernel.accept_sites(W,s,field,i,j,sig)
            counts[0]+=1
        else:
            if not dense:
                if abs(ru)>1.e-4:
                    kernel.accept_det(F,pos,inv,0,a,j,ru,tmp)
                    rd=kernel.row(F,pos,inv,1,b,i)
                    if abs(rd)>1.e-5 and abs(rd*ru-r)<=1.e-9*abs(r):
                        kernel.accept_det(F,pos,inv,1,b,i,rd,tmp)
                    else:
                        pos[1,b]=i;kernel.rebuild(F,pos,inv)
                else:
                    pos[0,a]=j;pos[1,b]=i;kernel.rebuild(F,pos,inv)
            kernel.accept_sites(W,s,field,i,j,1)
            kernel.accept_sites(W,s,field,j,i,2)
            counts[2]+=1
    return tests,worst,margin,tuple(counts)
def compare(real,audit,rng,dense,train):
    if dense:warm.warm(real.m.F,real.m.W,real.m.nn,real.pos,real.s,real.field,1)
    else:stats=real.step(1)
    tests,err,gap,counts=reference(audit,rng,dense,train)
    require(same(rng),'RNG progression')
    require(np.array_equal(real.pos,audit.pos) and np.array_equal(real.s,audit.s),'position')
    require(np.array_equal(real.field,audit.field),'Jastrow updates')
    if not dense:
        require(np.array_equal(real.inv,audit.inv),'inverse updates')
        require(counts==stats,'counts')
    return tests,err,gap
def trainmode(freq):
    dense=freq==0
    code,chains=setup()
    for i,c in enumerate(chains):
        rng=clone()
        shadow=kernel.Chain(c.m,None,c.pos)
        if i==3 or dense:
            total=0;maxerr=0.;mingap=math.inf
            limit=2 if freq==1 else 13
            for j in range(limit):
                n,e,g=compare(c,shadow,rng,dense,True)
                total+=n;maxerr=max(maxerr,e);mingap=min(mingap,g)
                if not dense:
                    print('step',freq,i,j+1,'tests',n,'residual %.8g, max log error %.6g, min gap %.6g'%(residual(c),e,g),flush=True)
                if not dense and (j==0 or freq==1):
                    for q in (c,shadow):q.reset(False)
            print('method',freq,'worker',i,'sweeps',limit,'agreements',total,'max log error %.8g, min gap %.8g'%(maxerr,mingap),flush=True)
            if i==3:
                print('worker 3 end signature',freq,c.pos[0,:10].tolist(),int(c.pos[0]@np.arange(112)),int(c.pos[1]@np.arange(112)),flush=True)
            if not dense:return
            c.reset(False)
            for j in range(31):c.step(12);c.reset()
        else:
            c.step(1);c.reset(False)
            for _ in range(36//freq):c.step(freq);c.reset()
            for _ in range(29):c.step(12);c.reset()
def validation(rep):
    manifest=json.loads((HOME/f'pure{rep}'/'manifest.json').read_bytes())
    require(manifest['rep']==rep and manifest['labels']==NAMES,'manifest')
    for j,b in enumerate(MODES):
        model=initial(b)
        for l,L in enumerate(LEVELS):
            tag=f'{L}_{b}';fam=90000+1000*rep+100*l+j
            m=state(model,np.array(manifest['states'][tag]))
            total=0;maxerr=0.;mingap=math.inf
            for i in range(16):
                u=np.random.default_rng(np.random.SeedSequence([30312030,fam,i]))
                code=int(u.integers(2**31));kernel.seed(code)
                c=kernel.Chain(m,u);shadow=kernel.Chain(m,None,c.pos)
                rng=np.random.RandomState(code)
                n,e,g=compare(c,shadow,rng,False,False)
                total+=n;maxerr=max(maxerr,e);mingap=min(mingap,g)
            print('validation',rep,tag,'chains 16 agreements',total,'max log error %.8g min gap %.8g'%(maxerr,mingap),flush=True)
if __name__=='__main__':
    for a in sys.argv[1:]:
        if a=='train':
            for f in (12,1,0):trainmode(f)
        elif a=='dense':trainmode(0)
        else:validation(int(a))
