"""Matched optimization with a common log amplitude and unmixed pairing bases."""
from relax import *
from sample import runone
import analyze,contrasts,hashlib,sys
from time import sleep
LEVELS=('Early','Uniform','Magnetic','Density','Release')
COUNT=16
def initial(branch):
    F=load(branch,1,[0.,0.,0.,0.,0.,1.]).F
    L=16;n=112
    if branch=='dBCS':
        F=(F+F.T)/2
        for shift in lattice(16)[2].T:
            if not np.array_equal(F[np.ix_(shift,shift)],F):raise ArithmeticError('uniformity')
    return jastrow(L,n,F,1.4,0.,[0.],[0.])
def make(r):
    root=HOME/'unmixed'
    path=HOME/('pure'+str(r))
    path.mkdir(exist_ok=True)
    vals={}
    for j,b in enumerate(MODES):
        m=initial(b)
        for recipe in LEVELS[1:]:
            kind=recipe.lower()
            train(b,kind,r,root,initial=m,offset=81000)
            loc=root/f'{b}_{kind}_{r}'
            with np.load(loc/'training.npz') as z:
                p=z['path']
                if not np.isfinite(p).all() or p.shape!=(33,27) or z['labels'].tolist()!=NAMES:raise ValueError(loc)
            if np.any(p[:17,1:11]):raise ArithmeticError('early fields')
            if recipe in ('Uniform','Density') and np.any(p[:,1:5]):raise ArithmeticError('spin')
            if recipe in ('Uniform','Magnetic') and np.any(p[:,5:11]):raise ArithmeticError('density')
            if recipe=='Uniform':
                common=p[:17].copy()
                vals['Early_'+b]=p[13:17].mean(0).tolist()
            elif not np.array_equal(p[:17],common):raise ArithmeticError('common path')
            vals[recipe+'_'+b]=p[29:33].mean(0).tolist()
    f=path/'manifest.json'
    contents=json.dumps(dict(labels=NAMES,rep=r,states=vals),allow_nan=False,indent=2).encode()
    if f.is_file() and f.read_bytes()!=contents:raise ArithmeticError('different checkpoints')
    f.write_bytes(contents)
    print(datetime.now(),'frozen',r,hashlib.sha256(contents).hexdigest(),flush=True)
    return path,vals
def test(r):
    folder=HOME/('pure'+str(r))
    man=json.loads((folder/'manifest.json').read_bytes())
    if man['rep']!=r or man['labels']!=NAMES:raise ValueError(folder)
    for i in range(COUNT):
        for l,L in enumerate(LEVELS):
            for j,b in enumerate(MODES):
                tag=L+'_'+b
                m=state(initial(b),np.array(man['states'][tag]))
                family=90000+1000*r+100*l+j
                runone(m,tag,i,folder,family)
                with np.load(folder/f'{tag}_{i:03d}.npz') as f:
                    if int(f['seed_family'])!=family:raise ValueError('family')
    analyze.report(folder,COUNT,LEVELS)
    contrasts.evaluate([folder.name],folder.name)
def square(r):
    import squared,square_analysis
    folder=HOME/('pure'+str(r))
    manifest=json.loads((folder/'manifest.json').read_bytes())
    target=folder/'square'
    target.mkdir(exist_ok=True)
    for name,p in manifest['states'].items():
        branch=name.split('_')[1]
        m=state(initial(branch),np.array(p))
        for i in range(COUNT):
            f=target/f'{name}_{i:03d}.npy'
            if f.exists():continue
            z=squared.sample(m,folder/f'{name}_{i:03d}.npz')
            if z.shape!=(80,4):raise ArithmeticError('shape')
            tmp=f.with_suffix('.partial.npy')
            np.save(tmp,z);tmp.replace(f)
        print(datetime.now(),'second moment',r,name,flush=True)
    square_analysis.analyze(folder.name)
if __name__=='__main__':
    mode=sys.argv[1]
    for r in map(int,sys.argv[2:]):
        if mode=='train':make(r)
        elif mode=='test':test(r)
        elif mode=='square':square(r)
        else:raise ValueError(mode)
