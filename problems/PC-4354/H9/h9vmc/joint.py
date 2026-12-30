"""Evaluate a diagonal observable after removing one nearest-neighbor singlet."""
from measure import *
import json,sys
from datetime import datetime
from math import sqrt
from pathlib import Path
LABELS=('one','spin2','charge2','lock','spin','both','aligned','opposite')
@njit(cache=True)
def mask(z,c,cut,cc):
    h=z*z*c.conjugate()
    a=z.real*z.real+z.imag*z.imag
    b=c.real*c.real+c.imag*c.imag
    s=a>=cut*cut;t=s and b>=cc*cc
    return np.array([1.,a,b,h.real,1.*(s),1.*(t),1.*(t and h.real>=abs(h.imag)),1.*(t and -h.real>=abs(h.imag))]),min(abs(a-cut*cut),abs(b-cc*cc),abs(abs(h.real)-abs(h.imag)) if t else 1.)
@lru_cache(None)
def lab(L):
    V=L*L
    x,y,nn,d2=lattice(L)
    v=np.exp(2j*np.pi*((L//2-1)*x+(L//2)*y)/L)
    c=v*v/V
    z=v/(2*V)
    i,j=bonds(L)
    far=geometry(L)[2]
    w=np.zeros((2*V,2*V),np.int8)
    for q in (i,j):
        for p in (i,j):w+=far[q[:,None],p]
    return i,j,z,c,w,int(far.sum())
@njit(cache=True)
def accumulate(W,s,field,pos,inv,ru,rd,defect,start,end,z,c,far,nfar,cut,cc):
    V=len(s)
    order=np.full((2,V),-1,np.int64)
    Z=0.j;C=0.j
    for a in range(pos.shape[1]):
        i=pos[0,a];j=pos[1,a]
        order[0,i]=a;order[1,j]=a
        Z+=z[i]-z[j];C+=c[i]+c[j]
    initial,margin=mask(Z,C,cut,cc)
    full=np.zeros(8);tail=full.copy()
    near=0;count=0
    for alpha in range(2*V):
        for flip in range(2):
            i=start[alpha] if flip==0 else end[alpha]
            k=end[alpha] if flip==0 else start[alpha]
            a=order[0,i];b=order[1,k]
            if a<0 or b<0:continue
            m,d=mask(Z-z[i]+z[k],C-c[i]-c[k],cut,cc)
            near+=int(d<=1.e-12);count+=1
            invba=inv[b,a]
            f=0.;tailval=0.
            for beta in range(2*V):
                for fl in range(2):
                    j=start[beta] if fl==0 else end[beta]
                    l=end[beta] if fl==0 else start[beta]
                    if (j!=i and s[j]&1) or (l!=k and s[l]&2):continue
                    r=ru[j,a]*rd[b,l]+invba*defect[j,l]
                    h=r*exp(dj2(W,s,field,i,j,k,l))
                    if (alpha+beta)%2==1:h=-h
                    f+=h
                    tailval+=h*far[alpha,beta]
            full+=m*f
            tail+=m*tailval
    return initial,full/(8*V*V),tail/(32*nfar),near+int(margin<=1.e-12),count+1
def evaluate(chain,cut=.12,cc=.02):
    m=chain.m
    return accumulate(m.W,chain.s,chain.field,chain.pos,chain.inv,*replacements(m,chain.pos,chain.inv),*lab(m.L),cut,cc)
def one(m,f):
    with np.load(f) as a:
        mag=np.unpackbits(a['mag'],axis=2)
        P=pair_map(a['p'],m.L)
    arr=[];near=0;k=0
    for j in range(23,mag.shape[1],24):
        pos=np.array([np.flatnonzero(z) for z in mag[:,j]])
        values=evaluate(Chain(m,None,pos))
        arr.append(np.stack(values[:3]))
        near+=values[3];k+=values[4]
    u=np.mean(arr,axis=0)
    err=max(abs(u[1,0]-P.mean()),abs(u[2,0]-P[geometry(m.L)[2]].mean()))
    if not np.isfinite(u).all() or not err<1.e-9:raise ArithmeticError((f,err))
    return u,near,k,err
def summ(rows):
    a=np.array([x[0] for x in rows])
    n=len(a)
    mean=a.mean(axis=0)
    est=np.stack([mean,a.std(axis=0,ddof=1)/sqrt(n)],axis=-1)
    b=a[:,1,:]
    loo=b.sum(0)-b
    if not (loo[:,0]>0).all():raise ArithmeticError('denominator')
    ratio=np.stack([mean[1]/mean[1,0],(loo/loo[:,:1]).std(axis=0)*sqrt(n-1)],axis=-1)
    def field(x):return dict(zip(LABELS,x.tolist()))
    return dict(ordinary=field(est[0]),uniform=field(est[1]),far=field(est[2]),conditional=field(ratio),
                far_remaining=field(np.stack([(a[:,2,:1]-a[:,2,:]).mean(axis=0),(a[:,2,:1]-a[:,2,:]).std(axis=0,ddof=1)/sqrt(n)],axis=-1)),
                near=sum(x[1] for x in rows),masks=sum(x[2] for x in rows),maxerr=max(x[3] for x in rows))
def run(folder):
    import pure
    path=HOME/folder
    manifest=json.loads((path/'manifest.json').read_bytes())
    out=HOME/'results'/'joint'
    out.mkdir(exist_ok=True,parents=True)
    results={}
    for b in MODES:
        t='Release_'+b
        model=pure.state(pure.initial(b) if folder.startswith('pure') else load(b,2),np.array(manifest['states'][t]))
        rows=[one(model,path/f'{t}_{i:03d}.npz') for i in range(16)]
        np.savez_compressed(out/f'{folder}_{b}.npz',means=np.array([x[0] for x in rows]),checks=np.array([x[1:] for x in rows]))
        results[b]=r=summ(rows)
        print(datetime.now(),folder,b,'J',r['uniform']['one'],'far',r['far']['one'],'spin',r['far']['spin'],'both',r['far']['both'],'near',r['near'],flush=True)
    (out/f'{folder}.json').write_text(json.dumps(results,allow_nan=False,indent=2))
if __name__=='__main__':
    for f in sys.argv[1:]:run(f)
