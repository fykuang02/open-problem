"""Replay of the first and thirteenth inverse checks for the pure validation protocol."""
from pathlib import Path
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from locate import *
from pure import HOME,MODES,LEVELS,NAMES,state
def run(rep):
    m=json.loads((HOME/f'pure{rep}'/'manifest.json').read_bytes())
    require(m['labels']==NAMES and m['rep']==rep,'manifest')
    for j,b in enumerate(MODES):
        start=initial(b)
        for l,L in enumerate(LEVELS):
            tag=f'{L}_{b}';fam=90000+1000*rep+100*l+j
            model=state(start,np.array(m['states'][tag]))
            before=[];after=[];later=[]
            for i in range(16):
                rng=np.random.default_rng(np.random.SeedSequence([30312030,fam,i]))
                code=int(rng.integers(2**31))
                kernel.seed(code)
                c=kernel.Chain(model,rng)
                before.append(residual(c));c.step(1);after.append(residual(c))
                c.reset(False);c.step(12);later.append(residual(c))
                if later[-1]>1e-5:print('risk',rep,tag,i,code,later[-1],flush=True)
            print('validation',rep,tag,'max start %.4g, sweep one %.4g, sweep 13 %.4g count over tolerance at sweep one %d'%(max(before),max(after),max(later),sum(u>1e-5 for u in after)),flush=True)
if __name__=='__main__':
    for r in map(int,sys.argv[1:]):run(r)
