"""Generate compact tables and matched independent-chain energy contrasts."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from pathlib import Path
import json,math,csv,sys
HOME=Path(__file__).resolve().parent
MODES=('Stripe','dBCS','Coex')
PAIRS=(('Coex','Stripe'),('Stripe','dBCS'),('Coex','dBCS'))
def check(t,msg):
    if not t:raise ArithmeticError(msg)
def jackratio(u,v):
    check(len(u)==len(v) and len(u)>=3 and np.min(v)>0,'ratio')
    theta=float(u.mean()/v.mean())
    loo=(u.sum()-u)/(v.sum()-v)
    return [theta,float(loo.std(ddof=0)*np.sqrt(len(u)-1))]
def orientation(folder,k):
    out={}
    with np.load(folder/(k+'_chain_moments.npz')) as f:
        for name,i,j in [('ns',2,0),('ns',4,0),('ss',7,8),('spinsq',7,8)]:
            out[name+f'_{i}_{j}_over_{j}_{i}']=jackratio(f[name][:,i,j],f[name][:,j,i])
    return out
def core(rows,weights,k):
    return [sum(rows[r][k][0]*v for r,v in weights.items()),math.sqrt(sum((rows[r][k][1]*v)**2 for r,v in weights.items()))]
def weight(s,t):
    return {s:1,t:-1}
def attach(out,label,rows,w):
    out[label]=dict(weights=w,**{k:core(rows,w,k) for k in ('energy','conn_far','variance','D','sdw','ns_2_0','spinsq_7_8','uniform')})
def evaluate(names,path,show=True):
    rows={}
    for name in names:
        folder=HOME/name
        cur=json.loads((folder/'summary.json').read_bytes())['states']
        check(not (set(rows)&set(cur)),'duplicate')
        for k,r in cur.items():
            r['orientation']=orientation(folder,k)
        rows.update(cur)
    levels=list(dict.fromkeys(k.split('_')[0] for k in rows))
    out={}
    for lev in levels:
        for i,j in PAIRS:
            k=lev+'_'+i;t=lev+'_'+j
            attach(out,k+' minus '+t,rows,weight(k,t))
    contrasts=[]
    if 'L1' in levels:contrasts=[('resolution',{'L2':1,'L1':-1})]
    if 'Release' in levels:
        contrasts=[('continuation',{'Uniform':1,'Early':-1}),('release',{'Release':1,'Early':-1}),
                   ('matched release',{'Release':1,'Uniform':-1})]
        if 'Magnetic' in levels:
            contrasts += [('magnetic versus uniform',{'Magnetic':1,'Uniform':-1}),
                          ('density versus uniform',{'Density':1,'Uniform':-1}),
                          ('magnetic given density',{'Release':1,'Density':-1}),
                          ('density given magnetic',{'Release':1,'Magnetic':-1}),
                          ('interaction refit',{'Release':1,'Magnetic':-1,'Density':-1,'Uniform':1})]
        if 'Spin' in levels:
            contrasts += [('spin alone',{'Spin':1,'Off':-1}),('spin with scalar',{'Release':1,'Scalar':-1}),
                          ('scalar alone',{'Scalar':1,'Off':-1}),('scalar with spin',{'Release':1,'Spin':-1}),
                          ('interaction',{'Release':1,'Spin':-1,'Scalar':-1,'Off':1}),
                          ('uniform refit',{'Off':1,'Uniform':-1})]
    for label,w in contrasts:
        for b in MODES:
            attach(out,label+' '+b,rows,{lev+'_'+b:v for lev,v in w.items()})
        for i,j in PAIRS:
            attach(out,label+' '+i+' minus '+j,rows,{lev+'_'+b:f*v for lev,v in w.items() for b,f in ((i,1),(j,-1))})
    z=dict(states=rows,contrasts=out)
    root=HOME/'results';root.mkdir(exist_ok=True)
    (root/(path+'.json')).write_text(json.dumps(z,indent=1,allow_nan=False))
    with (root/(path+'.csv')).open('w',newline='') as f:
        wr=csv.writer(f)
        fields=['energy','variance','conn_far','conn_trans_far','uniform','D','ns_2_0','ss_7_8','spinsq_7_8','spinsq_8_8']
        wr.writerow(['state']+[x for k in fields for x in (k,k+'_se')]+['charge_peak','spin_peak','maxR','max_drift_sigma','which','max_residual'])
        for tag,r in rows.items():
            ratio,what=max((abs(a)/b,k) for k,(a,b) in ((k,r[k]) for k in r if k.startswith('drift_')))
            peak=lambda k:'/'.join(str(t) for t in r['peaks_'+k][0][:2])
            wr.writerow([tag]+[x for k in fields for x in r[k]]+[peak('ns'),peak('spinsq'),max(r[k] for k in r if k.startswith('split_rhat')),ratio,what,r['maxerr']])
    if show:
        for k,r in rows.items():
            print(k,'E %.7f +/- %.7f'%tuple(r['energy']),'V %.5f'%r['variance'][0],'Q %.6f'%r['conn_far'][0])
        for k,v in out.items():
            if ('minus' in k and k.split('_')[0] in levels) or k.startswith('matched release ') or k.startswith('interaction '):
                print(k,'%.7f +/- %.7f'%tuple(v['energy']))
    return z
def run(name):
    if name=='fixed':return evaluate(['frozen'],'fixed')
    if name in ('0','1'):return evaluate(['test'+name],'matched'+name)
    if name in ('a0','a1'):return evaluate(['test'+name[1],'ablation'+name[1]],'factorial'+name[1])
    if name in ('pure0','pure1'):return evaluate([name],name)
    raise ValueError(name)
if __name__=='__main__':
    for name in sys.argv[1:] or ['fixed']:run(name)
