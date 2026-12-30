"""Local matrix element of (H-shift)^2. No division by an intermediate amplitude."""
from measure import *
from time import perf_counter,sleep
from datetime import datetime
import sys,json
@njit(cache=True,inline='always')
def edgepair(W,s,i,j,k,l,r,t):
    return (cross(W,s,i,s[i]-r,k,s[k]-t)+cross(W,s,i,s[i]-r,l,s[l]+t)
            +cross(W,s,j,s[j]+r,k,s[k]-t)+cross(W,s,j,s[j]+r,l,s[l]+t))
@njit(cache=True)
def h2(pos,s,field,W,nn,U,inv,ru,rd,defect,shift):
    n=pos.shape[1]
    e=np.zeros((8*n,4),np.int64)
    g=np.zeros((8*n,2))
    cnt=0; D=0
    place=np.full((2,len(s)),-1,np.int64)
    for i in range(len(s)):D+=s[i]==3
    v=U*D-shift
    linear=v; diagonal=v*v
    for bit in (1,2):
        for a in range(n):
            i=pos[bit-1,a]
            place[bit-1,i]=a
            for j in nn[i]:
                if s[j]&bit:continue
                e[cnt,0]=bit;e[cnt,1]=a;e[cnt,2]=i;e[cnt,3]=j
                amp=ru[j,a] if bit==1 else rd[a,j]
                logj=dj(W,s,field,i,j,bit)
                g[cnt,0]=amp;g[cnt,1]=logj
                ratio=amp*exp(logj)
                dchange=int((s[j]&(3-bit))!=0)-int((s[i]&(3-bit))!=0)
                diagonal-=(2*v+U*dchange)*ratio
                linear-=ratio
                cnt+=1
    # Two hops of the same spin not already represented by distinct
    # initially legal edges. Either the moved particle moves again or a
    # second particle moves into its vacated site.
    back=0.
    for p in range(cnt):
        r,a,i,j=e[p,0],e[p,1],e[p,2],e[p,3]
        for l in nn[j]:
            if l==i or not (s[l]&r):
                c=ru[l,a] if r==1 else rd[a,l]
                back+=c*exp(dj(W,s,field,i,l,r))
        for k in nn[i]:
            if s[k]&r:
                b=place[r-1,k]
                c=ru[j,b] if r==1 else rd[b,j]
                back-=c*exp(dj(W,s,field,k,j,r))
    both=0.
    for p in range(cnt):
        r,a,i,j=e[p,0],e[p,1],e[p,2],e[p,3]
        acc=0.
        for q in range(p+1,cnt):
            t,b,k,l=e[q,0],e[q,1],e[q,2],e[q,3]
            c=g[p,0]*g[q,0]
            if r==t:
                if a==b or j==l:continue
                c-=ru[l,a]*ru[j,b] if r==1 else rd[a,l]*rd[b,j]
            else:
                # All spin-up edges precede all spin-down edges.
                c+=inv[b,a]*defect[j,l]
                if i==k or i==l or j==k or j==l:
                    acc+=c*exp(dj2(W,s,field,i,j,k,l))
                    continue
            acc+=c*exp(g[p,1]+g[q,1]+edgepair(W,s,i,j,k,l,r,t))
        both+=acc
    return linear,diagonal+back+2*both
def local(c,shift):
    m=c.m
    return h2(c.pos,c.s,c.field,m.W,m.nn,m.U,c.inv,*replacements(m,c.pos,c.inv),shift)
def sample(m,path,every=24,shift=-.7*256):
    with np.load(path) as f:
        mag=np.unpackbits(f['mag'],axis=2)
        energies=f['energies'][int(f['burn']):,0]
    out=[]
    for j in range(every-1,len(energies),every):
        pos=np.array([np.flatnonzero(x) for x in mag[:,j]])
        c=Chain(m,None,pos)
        E,Q=local(c,shift)
        if abs(E+shift-energies[j])>2.e-6:raise ArithmeticError(('linear',path,j,E+shift,energies[j]))
        out.append((E,Q,Q-E**2,E+shift-energies[j]))
    r=np.array(out)
    if not np.isfinite(r).all():raise ValueError(path)
    return r
def process(folder,name,start):
    path=HOME/folder
    output=path/'square'
    output.mkdir(exist_ok=True)
    count=32 if folder=='frozen' else 16
    lev,b=name.split('_')
    if folder=='frozen':m=load(b,int(lev[1]))
    else:
        from relax import state
        m=state(load(b,2),np.array(json.loads((path/'manifest.json').read_bytes())['states'][name]))
    for i in range(count):
        p=output/f'{name}_{i:03d}.npy'
        if p.exists():continue
        z=sample(m,path/f'{name}_{i:03d}.npz')
        if z.shape!=(80,4):raise ArithmeticError('shape')
        tmp=output/f'{name}_{i:03d}.partial.npy'
        np.save(tmp,z)
        tmp.replace(p)
    print(datetime.now(),folder,name,round(perf_counter()-start,2),flush=True)
if __name__=='__main__':
    t=perf_counter()
    if len(sys.argv)==1:
        z=sample(load('Stripe',1),HOME/'frozen'/'L1_Stripe_000.npz')
        print('80 measurements',perf_counter()-t,'max linear discrepancy',np.max(abs(z[:,3])))
    levels={'frozen':('L1','L2'),'test':('Early','Uniform','Release'),'ablation':('Off','Spin','Scalar')}
    for f in sys.argv[1:]:
        for l in levels[f.rstrip('01')]:
            for b in MODES:process(f,l+'_'+b,t)
