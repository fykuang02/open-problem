"""Replay archived decisions after reset, following the same stream. No refits or replacement."""
from decisions import *
def paths():
    rows=list(csv.DictReader((root/'first_sweeps.csv').open()))
    require(len(rows)==480,'complete sweep report')
    rows={(int(r['rep']),r['tag'],int(r['index'])):r for r in rows}
    for rep,p,tag,family,m in starts():
        for i in range(16):
            record=rows[rep,tag,i]
            hit=int(record['wrong'])>0
            yield rep,p,tag,family,m,i,record,hit
def replay(mode):
    recorded=[];issues=[]
    for rep,p,tag,family,m,i,record,hit in paths():
        if hit!=(mode=='flagged'):continue
        real,c,rng,code=prepare(m,family,i)
        require(code==int(record['seed']),'seed')
        meta=dict(rep=rep,tag=tag,index=i,seed=code)
        inspect_sweep(c,real,rng,1,meta,issues,False)
        real.reset(False);c.reset(False)
        length=2688 if hit else 1
        select={1} if not hit else set(range(1,13))|{769,2688}
        with np.load(p/f'{tag}_{i:03d}.npz') as f:
            require((int(f['seed_index']),int(f['seed_family']),int(f['burn']),int(f['steps']))==(i,family,768,1920),'archive')
            stats=f['stats'];energy=f['energies']
            if hit:
                pos=np.unpackbits(f['mag'],axis=2)
                slots=f['end_pos']
        nt=nw=0;stats0=stats
        for k in range(1,length+1):
            if k in select:
                if k>13:
                    c=kernel.Chain(m,None,real.pos)
                    c.field=real.field.copy();c.inv=real.inv.copy();c.s=real.s.copy()
                    from trajectory import clone
                    rng=clone()
                # Tap the actual accepted counts without advancing the generator twice.
                keep=real.step
                counts=[]
                def tap(n):
                    t=keep(n);counts.append(t);return t
                real.step=tap
                n,w,err,gap=inspect_sweep(c,real,rng,k+1,meta,issues)
                real.step=keep
                vals=counts[0]
                nt+=n;nw+=w
                recorded.append(dict(**meta,sweep=k+1,proposals=n,differences=w,max_log_error=err,min_abs_ref=gap))
            else:vals=real.step(1)
            if k%12==0:real.reset()
            require(np.array_equal(stats0[k-1],vals) and np.array_equal(energy[k-1],real.e()),('record',meta,k))
            if k>768:
                require(np.array_equal(real.s,pos[0,k-769]+2*pos[1,k-769]),('positions',meta,k))
        if hit:
            require(np.array_equal(real.pos,slots),'end state')
            print(rep,tag,i,'compared',nt,'differences',nw,'all 2688 records and 1920 configurations matched',flush=True)
    with (root/f'after_{mode}.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,list(recorded[0]));w.writeheader();w.writerows(recorded)
    if issues:(root/f'after_{mode}_issues.json').write_text(json.dumps(issues))
    print(mode,'sweeps',len(recorded),'comparisons',sum(x['proposals'] for x in recorded),'discrepancies',len(issues))
if __name__=='__main__':
    for label in sys.argv[1:]:
        require(label in ('flagged','others'),'mode')
        replay(label)
