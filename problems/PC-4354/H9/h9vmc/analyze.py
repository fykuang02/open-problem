"""Chain-level inference for the predeclared 16-square fixed states."""
from measure import *
import json,sys
from math import sqrt
L=16;V=L*L
dmap,sg,far,disp=geometry(L)
x,y,nn,d2=lattice(L)
def Dg(g):
    return g[nn[:,0]]+g[nn[:,1]]-g[nn[:,2]]-g[nn[:,3]]
def background(g):
    u,d=g
    us,ds=Dg(u),Dg(d)
    return (u*Dg(ds.T).T+d*Dg(us.T).T+Dg(u.T).T*ds+us*Dg(d.T).T)/32
def rhat(a):
    m,n=a.shape
    chunks=a.reshape(2*m,n//2)
    s=chunks.mean(axis=1).var(ddof=1)
    w=chunks.var(axis=1,ddof=1).mean()
    return float(np.sqrt(1-2/n+s/w))
def stats(x):
    x=np.asarray(x)
    return float(x.mean()),float(x.std(ddof=1)/sqrt(len(x)))
def ustat(g,fn):
    # Exact order-two U-statistic using diagonal subtraction.
    n=len(g)
    a=g.mean(axis=0)
    fa=fn(a)
    fi=np.array([fn(z) for z in g])
    u=(n*fa-fi.mean(0))/(n-1)
    if n<3:raise ValueError
    loo=np.array([((n-1)**2*fn((n*a-z)/(n-1))-fi.sum(0)+f)/((n-1)*(n-2)) for z,f in zip(g,fi)])
    return n*u-(n-1)*loo
def single(file):
    with np.load(file) as f:
        burn=int(f['burn'])
        if f['seed_index'].item()!=int(file.stem[-3:]):raise ValueError('seed')
        en=f['energies'][burn:]
        mag=np.unpackbits(f['mag'],axis=2).astype(float)
        g=f['g']; t=f['t']; p=f['p']
        err=float(f['maxerr']);checks=f['checks'].max(0)
        acc=f['stats'][burn:]
    if not np.all(mag.sum(axis=2)==112):raise ValueError('count')
    if np.max(abs((mag[0]*mag[1]).sum(axis=1)-en[:,1]))!=0:raise ValueError('D')
    g=(g+g.transpose(0,2,1))*.5
    s=(mag[0]-mag[1])/2
    n=mag[0]+mag[1]-7/8
    ss=power(s,L);nc=power(n,L)
    tr=structure(t,L)
    if abs(tr.mean()-7/16+en[23::24,1].mean()/V)>1.e-10:raise ValueError('spin sum')
    if abs(ss.mean()-(.875-2*en[:,1].mean()/V)/4)>1.e-10:raise ValueError('Szz sum')
    if abs(nc.mean()-(.875*(1-.875)+2*en[:,1].mean()/V))>1.e-10:raise ValueError('density sum')
    sp=ss.mean(axis=0)
    raw=pair_map(p,L)
    if abs(p.sum()/(4*V*V)-raw.mean())>1e-10:
        # Delta has opposite signs in the two directions.
        signs=np.tile([1,-1],V)
        if abs(signs@p@signs/(4*V*V)-raw.mean())>1e-10:raise ValueError('pair sum')
    return dict(energy=en[:,0]/V,D=en[:,1]/V,g=g,raw=raw[far].mean(),uniform=raw.mean(),
        pdisp=structure(raw,L),ss=sp,ns=nc.mean(axis=0),sm=tr,sdw=ss[:,7,8],cdw=nc[:,4,0],
        spinsq=sp+tr,kin=-(g[:,np.arange(V)[:,None],nn]).sum()/V,
        acceptance=acc[:,0].mean()/(224+16),swap=acc[:,2].sum()/acc[:,1].sum(),
        err=err,checks=checks,moment=(s*np.cos(2*np.pi*(x*7+y*8)/16)).sum(axis=1)/V)
def summarize(folder,tag,nchains):
    rows=[single(folder/f'{tag}_{i:03d}.npz') for i in range(nchains)]
    idx=np.arange(nchains)
    a={k:np.stack([r[k] for r in rows]) for k in rows[0]}
    del rows
    res=dict(tag=tag,n=nchains,sweeps=a['energy'].shape[1],maxerr=float(a['err'].max()),maxobs=a['checks'].max(0).tolist())
    for k in ('energy','D','sdw','cdw','moment'):
        res['split_rhat_'+k]=rhat(a[k])
        r=a[k].reshape(nchains,2,-1).mean(axis=2)
        res['drift_'+k]=stats(r[:,1]-r[:,0])
    for k in ('energy','D','raw','uniform','kin','sdw','cdw','moment','acceptance','swap'):
        res[k]=stats(a[k].reshape(nchains,-1).mean(1))
    res['energy_tails']=[float(z) for z in np.quantile(a['energy'],[0,.001,.01,.5,.99,.999,1])]
    e=a['energy']+.7
    e2=ustat(e.mean(1),lambda z:z*z)
    res['variance']=stats(V*((e*e).mean(1)-e2))
    res['var_chain_median']=float(np.median(V*np.var(e,axis=1)))
    mask=far
    def what(g):
        h=background(g)
        p=background(avg_g(g,L))
        return np.array([h[mask].mean(),p[mask].mean(),h.mean(),p.mean()])
    norms=ustat(a['g'],what)
    for i,k in enumerate(['far','trans_far','uniform','trans_uniform']):
        res['wick_'+k]=stats(norms[:,i])
        res['conn_'+k]=stats(a['raw' if i<2 else 'uniform']-norms[:,i])
    for k in ('ss','ns','sm','spinsq','pdisp'):
        H=a[k];order=np.argsort(H.mean(0).ravel())[::-1]
        res['peaks_'+k]=[(*map(int,np.unravel_index(j,(L,L))),*stats(H.reshape(nchains,-1)[:,j])) for j in order[:5]]
        for i,j in [(0,0),(4,0),(2,0),(7,8),(8,8),(8,7)]:
            res[k+f'_{i}_{j}']=stats(H[:,i,j])
    np.savez(folder/(tag+'_chain_moments.npz'),**{k:v for k,v in a.items() if k not in ('g','checks')},wick=norms)
    return res
def report(folder,nchains=32,levels=('L1','L2')):
    report={}
    diffs={}
    for lev in levels:
        for tag in MODES:
            k=lev+'_'+tag
            r=summarize(folder,k,nchains)
            report[k]=r
            print(k,*[str(key)+'='+'%.7f+/-%.7f'%tuple(r[key]) for key in ['energy','variance','conn_far','conn_trans_far']],flush=True)
        for i,j in [(1,0),(1,2),(2,0)]:
            k=lev+'_'+MODES[i];t=lev+'_'+MODES[j]
            diff={}
            for stat in ('energy','D','variance','conn_far','sdw','cdw','uniform'):
                ec,se=report[k][stat];ed,sd=report[t][stat]
                diff[stat]=[ec-ed,float(np.hypot(se,sd))]
            diffs[k+' minus '+t]=diff
    (folder/'summary.json').write_text(json.dumps(dict(states=report,differences=diffs),allow_nan=False,indent=2))
if __name__=='__main__':
    rng=np.random.default_rng(423)
    g=rng.normal(size=(2,256,256))
    if np.max(abs(background(g)-pair_map(wick(g,L),L)))>1e-11:raise ArithmeticError('wick')
    if len(sys.argv)>1 and sys.argv[1]=='test':
        r=single(HOME/'frozen/L1_Stripe_000.npz')
        print('one chain passed all sum checks')
    else:
        report(HOME/'frozen')
