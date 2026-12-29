"""Cross-check tables against FFTs and independently formed weighted ratios."""
import csv
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from source import snapshots,OUT,HERE
from harmonic import require
import audit_mix


def rows(name):
    with (OUT/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def ck(x,y):
    np.testing.assert_allclose(float(x),float(y),rtol=1e-10,atol=5e-13)


def check_grid(o,r):
    n,_,L,_=o.shape
    a,b=map(int,r['target'].split())
    mode=np.empty((n,L,L))
    for j in range(0,n,128):
        up,dn=o[j:j+128].astype(float).transpose(1,0,2,3)
        v=up+dn-.875 if r['channel']=='N' else (up-dn)/2
        mode[j:j+128]=abs(np.fft.fft2(v))**2/L**2
    gap=mode[:,a,b,None,None]-mode
    if r['state']=='tp0_L32_nngpeps':
        # Verify both endpoints of the normalized optimization numerically, without
        # sorting or using an upper bound on the total weight. Every competitor is
        # tested at the lower threshold. A single witness suffices at the upper one.
        if r['channel']=='N':
            bounds=(21877624/67108864,21878993/67108864)
        else:
            bounds=(4426500748/268435456,4426540465/268435456)
        for j,t in enumerate(bounds):
            diff=gap-t
            obj=np.minimum(361*diff,961*diff).mean(0)
            obj[a,b]=obj[-a,-b]=np.inf
            ix=np.unravel_index(obj.argmin(),obj.shape)
            require((1-2*j)*obj[ix]>0,'normalized grid comparison')
            print('normalized',r['channel'],t,'residual minimum',obj[ix],tuple(map(int,ix)))
            del diff,obj
    np.minimum(gap,.76**2/1.24**2*gap,out=gap)
    g=gap.mean(0)
    g[a,b]=g[-a,-b]=np.inf
    require(float(r['lower'])<=g.min() and g.min()-float(r['lower'])<.06,'fft gap')
    require(int(r['mean_lower_num'])/int(r['mean_den'])<=mode[:,a,b].mean()
            <=int(r['mean_upper_num'])/int(r['mean_den']),'peak')
    print(r['state'],r['channel'],'FFT margin',g.min(),'certified',r['lower'])


def direct(o):
    # Explicit sum over clockwise/unordered row-pairs by simple distance tests.
    L=o.shape[-1]
    spin=np.fft.ifft((o[:,0].astype(float)-o[:,1])/2,axis=1)[:,7*L//16,:].copy()
    spin[:,1::2]*=-1
    ch=np.fft.ifft(o.sum(1)-7/8,axis=1)[:,7*L//8,:].copy()
    phase=spin.mean(1)**2
    charge=ch.mean(1)
    b=(charge.conj()*phase).real
    d=0
    n=0
    p=L//4
    for j in range(p,L-p+1):
        for k in range(j+p,L-p+1):
            d=d+(np.roll(spin,-j,1)*np.roll(spin,-k,1)*ch.conj()).real.mean(1)
            n+=1
    require(n==(p+1)*(p+2)//2,'triangle count')
    return b,d/n,abs(charge)**2,abs(charge-1.5*phase)**2


def main(folder):
    cert=json.loads((OUT/'exact.json').read_bytes())
    robust={x['state']:x for x in rows('robust')}
    data={(x['state'],x['axis']):x for x in rows('mix')}
    for state,o in snapshots(folder):
        ds=[]
        for axis,t in [('x',o),('y',o.swapaxes(2,3))]:
            b,d,p,res=direct(t)
            ds.append(d)
            x=data[state,axis]
            ck(b.mean(),x['B'])
            ck(d.mean(),x['D'])
            ck(1-res.sum()/p.sum(),x['R_fixed'])
            doc=cert[state+'_'+axis]
            require(int((b>1e-15).sum())==doc['positive_lower'],'signs')
            if state in robust and axis=='x':
                r=robust[state]
                v=(1-int(r['Rfixed_lower'])/1.e9)*p-res
                require(np.minimum(v*.76**2,v*1.24**2).sum()>0,'residual')
        if state in robust:
            v=ds[0]-ds[1]-int(robust[state]['D_minus_rot_lower'])/1.e9
            require(np.minimum(v*.76**2,v*1.24**2).sum()>0,'separation')
        for r in rows('allgrid'):
            if r['state']==state and r['lower'] and r['domain']=='all':
                check_grid(o,r)
    for L in (16,32):
        b,d,r=audit_mix.check(Path(folder),L)
        src=data[f'tp0_L{L}_nngpeps','x']
        for k,v in zip(('B','D','R'),(b,d,r)):
            ck(v,src[k])
    print('Independent numerical cross-checks passed.')


if __name__=='__main__':
    main(sys.argv[1])
