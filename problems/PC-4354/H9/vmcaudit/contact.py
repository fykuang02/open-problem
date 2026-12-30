"""Independent postprocessing of the archived per-chain moments. No sampler imports."""
from support import require, V, K
from pathlib import Path
import json, os, sys
for s in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[s]='1'
import numpy as np
SOURCE=Path(os.environ.get('H9_SAMPLER',Path(__file__).resolve().parents[1]/'h9vmc'))
L=16
sites=np.arange(V)
x,y=divmod(sites,L)
i=np.repeat(sites,2);j=np.where(np.arange(2*V)%2==0,(i+16)%256,16*(i//16)+(i+1)%16)
eta=np.tile([1.,-1.],V)
D=np.zeros((V,V));D[i,j]=D[j,i]=eta
B=np.zeros((V,2*V));B[i,np.arange(2*V)]=B[j,np.arange(2*V)]=eta/4
far=(np.abs((x[:,None]-x+8)%16-8)**2+np.abs((y[:,None]-y+8)%16-8)**2)>=32
require(np.all(far.sum(0)==159),'far count')
def inner(a,b):
    # Bilinear expansion of the four Wick terms as spatial matrix products.
    w,z=a;u,v=b
    q=(w*(D@v@D)+z*(D@u@D)+(w@D)*(D@v)+(z@D)*(D@u))/32
    return q[far].mean(),q.mean()
def stats(x):
    n=len(x)
    return np.mean(x),np.std(x,ddof=1)/n**0.5
def report(path):
    s=json.loads((path/'summary.json').read_bytes())
    levels=list(dict.fromkeys(k.split('_')[0] for k in s['states']))
    for tag,t in s['states'].items():
        m=t['n']
        lev,b=tag.split('_')
        r=['Stripe','dBCS','Coex'].index(b)
        family=100*int(lev[1])+r if lev in ('L1','L2') else 20000+1000*int(path.name[-1])+100*levels.index(lev)+r
        contacts=trace=0.
        means=[];Davg=[];squares=[];normal=[];raw=[];sd=[];cd=[];sg=[]
        allg=np.zeros((2,V,V))
        for z in range(m):
            with np.load(path/f'{tag}_{z:03d}.npz') as f:
                require((int(f['seed_index']),int(f['seed_family']))==(z,family),'seed')
                require((int(f['burn']),int(f['steps']))==(768,1920),'size')
                mag=np.unpackbits(f['mag'],axis=2).astype(float)
                require(np.all(mag.sum(axis=2)==112),'spin populations')
                u,d=mag[:,23::24]
                G=f['g']
                T=f['t']
                pair=f['p']
                en=f['energies'][768:]
            require(np.array_equal((mag[0]*mag[1]).sum(axis=1),en[:,1]),'D trace')
            require(np.array_equal(np.flatnonzero(u[-1]),np.flatnonzero(mag[0,-1])),'sampling phase')
            contacts=max(contacts,
                abs(np.diagonal(G,axis1=1,axis2=2)-np.array([u.mean(0),d.mean(0)])).max(),
                abs(T.diagonal()-(u*(1-d)).mean(0)).max(),
                abs(2*pair.diagonal()-(u[:,i]*d[:,j]+u[:,j]*d[:,i]).mean(0)+T[i,j]+T[j,i]).max())
            trace=max(trace,abs(en[23::24,0].mean()-8*en[23::24,1].mean()+G[:,i,j].sum()+G[:,j,i].sum()))
            require(contacts<1e-11 and trace<1e-8,(tag,z,contacts,trace))
            rawmat=B@pair@B.T
            raw.append((rawmat[far].mean(),rawmat.mean()))
            H=(G+np.swapaxes(G,1,2))/2
            allg+=H
            means.append(en[:,0].mean()/V)
            Davg.append(en[:,1].mean()/V)
            squares.append((en[:,0]@en[:,0])/len(en))
            sd.append((abs((mag[0]-mag[1])@np.exp(2j*np.pi*(7*x+8*y)/16))**2).mean()/(4*V))
            cd.append((abs((mag[0]+mag[1]-7/8)@np.exp(2j*np.pi*4*x/16))**2).mean()/V)
            sg.append(H)
        a=np.array(means)
        sq=np.array(squares)
        # Cross-chain moment for the squared mean and Wick subtraction.
        var=(sq.mean()-V**2*((a.sum()**2-a@a)/(m*(m-1))))/V
        xprod=np.array([np.array(inner(h,allg-h))+np.array(inner(allg-h,h)) for h in sg])
        normal=xprod.sum(0)/2
        val=np.array(raw)
        Q=val.mean(0)-normal/(m*(m-1))
        loo=(val.sum(0)-val)/(m-1)-(normal-xprod)/((m-1)*(m-2))
        qse=np.sqrt((m-1)*np.var(loo,axis=0))
        vdrop=((sq.sum()-sq)/(m-1)-V**2*((a.sum()-a)**2-(a@a-a*a))/((m-1)*(m-2)))/V
        vse=np.sqrt((m-1)*np.var(vdrop))
        audit=dict(energy=stats(means),D=stats(Davg),variance=[var,vse],
                   raw=stats(val[:,0]),uniform=stats(val[:,1]),sdw=stats(sd),cdw=stats(cd),
                   conn_far=[Q[0],qse[0]],conn_uniform=[Q[1],qse[1]])
        delta=max(abs(np.array(pair)-t[key]).max() for key,pair in audit.items())
        require(delta<5e-11,(tag,audit,delta))
        print(tag,m,'chains','contact %.3g  kinetic %.3g  statistics %.3g'%(contacts,trace,delta),
               'energy %.8f +/- %.8f'%audit['energy'],flush=True)
    for name,stats2 in s['differences'].items():
        a,b=name.split(' minus ')
        for label,q in stats2.items():
            ea,sa=s['states'][a][label]; eb,sb=s['states'][b][label]
            require(np.max(abs(np.array(q)-[ea-eb,(sa*sa+sb*sb)**.5]))<1e-13,'difference')
if __name__=='__main__':
    for d in sys.argv[1:] or ['frozen']:
        report(SOURCE/d)
