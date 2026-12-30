"""Instrument the published kernel along the saved paths. Never change a decision."""
from pathlib import Path
import sys,os,math,json,csv
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'h9methodaudit'))
from trajectory import (kernel,border,near,initial,LEVELS,MODES,HOME,NAMES,state,
                        np,same,require,reverse_score)
def inspect_sweep(c,actual,rng,step,meta,issues,compare=True):
    m=c.m;F=m.F;W=m.W;s=c.s;field=c.field;pos=c.pos;inv=c.inv
    tmp=np.empty(112)
    counts=[0]*3
    tests=0;gap=math.inf;error=0.;wrong=0
    if compare:v=reverse_score(m,pos,False)
    for z in range(304):
        spin=-1;b=-1
        if z<240:
            spin=rng.randint(2);sig=spin+1;a=rng.randint(112)
            i=pos[spin,a]
            j=near[i,rng.randint(4)] if z<224 else rng.randint(256)
            if j in pos[spin]:continue
            r=kernel.row(F,pos,inv,spin,a,j)
            dj=kernel.dj(W,s,field,i,j,sig)
            if compare:q=pos.copy();q[spin,a]=j
        else:
            i=rng.randint(256);j=near[i,rng.randint(4)] if z<272 else rng.randint(256)
            if s[i]==2 and s[j]==1:i,j=j,i
            if s[i]!=1 or s[j]!=2:continue
            a=np.flatnonzero(pos[0]==i)[0];b=np.flatnonzero(pos[1]==j)[0]
            ru,r=border(F,pos,inv,i,j,a,b,tmp)
            dj=kernel.dj2(W,s,field,i,j,j,i)
            counts[1]+=1
            if compare:q=pos.copy();q[0,a]=j;q[1,b]=i
        require(r!=0 and math.isfinite(r),'ratio')
        u=rng.random_sample()
        test=2*(math.log(abs(r))+dj)-math.log(u)
        tests+=1
        if compare:
            cand=reverse_score(m,q,False)
            ref=2*(cand-v)-math.log(u)
            delta=abs(test-ref)
            gap=min(gap,abs(ref));error=max(error,delta)
            if (test>0)!=(ref>0):
                wrong+=1
                issues.append(dict(**meta,sweep=step,z=z,spin=int(spin),a=int(a),b=int(b),i=int(i),j=int(j),
                  ratio=float(r),dj=float(dj),u=float(u),incremental=float(test),fresh=float(ref),
                  before=pos.tolist()))
        if test<=0:continue
        if compare:v=cand
        if z<240:
            kernel.accept_det(F,pos,inv,spin,a,j,r,tmp)
            kernel.accept_sites(W,s,field,i,j,sig)
            counts[0]+=1
        else:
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
    hit=actual.step(1)
    require(same(rng) and tuple(counts)==hit,'state or acceptances')
    for key in ('pos','s','field','inv'):
        require(np.array_equal(getattr(c,key),getattr(actual,key)),('mismatch',meta,step,key))
    return tests,wrong,error,gap
def starts():
    for j,b in enumerate(MODES):
        start=initial(b)
        for rep in [0,1]:
            p=HOME/f'pure{rep}'
            man=json.loads((p/'manifest.json').read_bytes())
            require(man['labels']==NAMES and man['rep']==rep,'manifest')
            for l,L in enumerate(LEVELS):
                tag=L+'_'+b
                m=state(start,np.array(man['states'][tag]))
                yield rep,p,tag,90000+1000*rep+100*l+j,m
def prepare(m,family,i):
    rng=np.random.default_rng(np.random.SeedSequence([30312030,family,i]))
    code=int(rng.integers(2**31));kernel.seed(code)
    actual=kernel.Chain(m,rng);c=kernel.Chain(m,None,actual.pos)
    return actual,c,np.random.RandomState(code),code
def main():
    errors=[];rows=[]
    for rep,p,tag,family,m in starts():
        ns=len(rows)
        for i in range(16):
            actual,c,rng,code=prepare(m,family,i)
            meta=dict(rep=rep,tag=tag,index=i,seed=code)
            total,bad,err,gap=inspect_sweep(c,actual,rng,1,meta,errors)
            resid=np.max(abs(m.F[np.ix_(*actual.pos)]@actual.inv-np.eye(112)))
            actual.reset(False)
            z=actual.step(1);e=actual.e()
            with np.load(p/f'{tag}_{i:03d}.npz') as f:
                require(int(f['seed_family'])==family and int(f['seed_index'])==i,'seed')
                require(np.array_equal(f['stats'][0],z) and np.array_equal(f['energies'][0],e),('first stored',meta))
            rows.append(dict(**meta,tests=total,wrong=bad,max_log_error=err,min_abs_ref=gap,pre_reset=resid))
        print(rep,tag,'proposals',sum(r['tests'] for r in rows[ns:]),'differences',sum(r['wrong'] for r in rows[ns:]),
              'chains',[r['index'] for r in rows[ns:] if r['wrong']],flush=True)
        (root/'events.json').write_text(json.dumps(errors,allow_nan=False,indent=1))
        with (root/'first_sweeps.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    print('complete',len(rows),sum(r['tests'] for r in rows),len(errors))
if __name__=='__main__':main()
