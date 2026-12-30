"""Matched variational relaxations of the fixed #9337 L2 states."""
from kernel import *
from datetime import datetime
from math import pi
from sys import argv
import json

# The rows are translational and bond-reflection even, with an optional stripe field.
def directions(L=16):
    x,y,nn,d2=lattice(L);V=L*L
    q=CHARGE-7/8
    z=SPIN
    f=DOUB-.04
    h=[np.tile(DOUB,(V,1))]; hn=['D']
    ed=[]; en=[]
    for d in (1,2,4,5):
        ii,jj=np.where(np.triu(d2==d,1))
        for name,v in [('qq',np.outer(q,q)),('zz',np.outer(z,z)),
                       ('fq',np.outer(f,q)+np.outer(q,f)),('ff',np.outer(f,f))]:
            ed.append((ii,jj,v))
            en.append(name+str(d))
    for k in [1,3,5,7]:
        hn.append(f'S{k}')
        h.append(np.outer(np.sin(k*pi*(x+.5)/8)*(-1.)**(x+y),SPIN))
    for name,u in [('C',q),('U',f)]:
        for k in [2,4,6]:
            hn.append(name+str(k))
            h.append(np.outer(np.cos(k*pi*(x+.5)/8),u))
    # 17 uniform directions and the other 10 directions are stripe fields
    isite=np.concatenate([a for a,b,v in ed])
    jsite=np.concatenate([b for a,b,v in ed])
    ofs=np.cumsum(np.array([0]+[len(a) for a,b,v in ed]))
    return np.ascontiguousarray(h),np.ascontiguousarray(isite),np.ascontiguousarray(jsite),np.array([v for a,b,v in ed]),ofs,hn+en
H,EI,EJ,K,SPLIT,NAMES=directions()
def state(base,t):
    h=base.h+(t[:len(H)]@H.reshape(len(H),-1)).reshape(base.h.shape)
    w=base.W.copy()
    for k,g in enumerate(t[len(H):]):
        i=EI[SPLIT[k]:SPLIT[k+1]];j=EJ[SPLIT[k]:SPLIT[k+1]]
        w[i,j]+=g*K[k]; w[j,i]+=g*K[k].T
    return Model(base.L,base.n,base.F,h,w,base.nn,base.U)
@njit(cache=True)
def features(s,h,ii,jj,v,ofs):
    out=np.zeros(len(h)+len(v))
    for k in range(len(h)):
        z=0.
        for a in range(len(s)):z+=h[k,a,s[a]]
        out[k]=z
    for k in range(len(v)):
        z=0.
        for a in range(ofs[k],ofs[k+1]):z+=v[k,s[ii[a]],s[jj[a]]]
        out[len(h)+k]=z
    return out
def obs(c):
    return features(c.s,H,EI,EJ,K,SPLIT)
def verify():
    rng=np.random.default_rng(12824)
    m=load('dBCS',2)
    t=rng.normal(size=len(NAMES))*.04
    r=state(m,t)
    c=Chain(m,rng)
    seed(1)
    err=[]
    for j in range(48):
        c.step(1)
        if j%12==11:c.reset()
        err.append(abs((r.log_j(c.s)-m.log_j(c.s))-t@obs(c)))
    if max(err)>1.e-10:raise ArithmeticError(err)
    print('feature maximum residual',max(err))
def natural(e,z,active,step,ridge,trust):
    # Solve a scaled stochastic reconfiguration system for log-amplitude parameters.
    centered=z[:,active]-z[:,active].mean(0)
    root=np.maximum(centered.std(0),.6)
    A=centered/root
    cov=A.T@A/len(A); rhs=-A.T@(e-e.mean())/len(A)
    drive=np.linalg.solve(cov+ridge*np.eye(len(active)),rhs)
    upd=step*drive; s=np.sqrt(upd@cov@upd)
    if s>trust:upd*=trust/s
    delta=np.zeros(z.shape[1])
    delta[active]=upd/root
    return delta,float(2*upd@rhs),float(s)
def train(branch,recipe,rep,folder,iterations=32,nchains=5,length=192,initial=None,offset=9100):
    if recipe not in ['uniform','release','direct','magnetic','density']:raise ValueError(recipe)
    loc=folder/(branch+'_'+recipe+'_'+str(rep))
    if (loc/'complete.json').is_file():return
    loc.mkdir(parents=True,exist_ok=True)
    # All recipes for a branch use the same initial seed to isolate the effect of release.
    key=offset+100*MODES.index(branch)+rep
    rng=np.random.default_rng(np.random.SeedSequence([30312030,key]))
    m=load(branch,2) if initial is None else initial
    t=np.zeros(len(NAMES))
    seed(int(rng.integers(2**31)))
    workers=[Chain(m,rng) for _ in range(nchains)]
    for c in workers:
        # Pure training replicate 1 uses a full determinant for each proposal
        # during the first 13 discarded sweeps, identically across every branch.
        direct_warm=(offset==81000 and rep==1)
        if direct_warm:
            from warm import dense
            dense(c)
        else:
            c.step(1);c.reset(False)
        for j in range(31 if direct_warm else 32):
            c.step(12);c.reset()
    record=[]; params=[t.copy()]
    for k in range(iterations):
        model=state(m,t)
        energies=[]; f=[]
        for c in workers:
            c.m=model
            c.reset(False)
            for j in range(24+length):
                c.step(1)
                if j%12==11:c.reset()
                if j>=24:
                    energies.append(c.e()[0])
                    f.append(obs(c))
        e=np.array(energies);z=np.array(f)
        direct=recipe=='direct' or (recipe=='release' and k>=iterations//2)
        active=np.arange(len(NAMES)) if direct else np.r_[0,len(H):len(NAMES)]
        if k>=iterations//2:
            if recipe=='magnetic':active=np.r_[0:5,len(H):len(NAMES)]
            if recipe=='density':active=np.r_[0,5:len(NAMES)]
        step=.045 if k%16<11 else .021
        dt,drop,shift=natural(e,z,active,step,.075,.24)
        record.append(dict(it=k,branch=branch,recipe=recipe,rep=rep,e=float(e.mean()/256),var=float(e.var()/256),D=float(z[:,0].mean()/256),S1=float(z[:,1].mean()/256),C2=float(z[:,5].mean()/256),predicted=drop/256,step=shift,maxresid=max(c.maxerr for c in workers)))
        if not np.isfinite(dt).all():raise ValueError('update')
        t+=dt
        params.append(t.copy())
        np.savez(loc/'training.npz',path=np.array(params),labels=np.array(NAMES),energies=np.array([r['e'] for r in record]))
        (loc/'training.json').write_text(json.dumps(record,indent=2))
        if k%4==3:print(datetime.now().isoformat(timespec='seconds'),branch,recipe,rep,'step',k+1,'e',np.mean([r['e'] for r in record[-4:]]),flush=True)
    # deterministic choice without picking the best endpoint
    np.savez(loc/'frozen.npz',early=np.mean(params[13:17],axis=0),late=np.mean(params[-4:],axis=0))
    (loc/'complete.json').write_text(json.dumps(record[-1]))
if __name__=='__main__':
    if len(argv)==1:verify()
    else:train(argv[1],argv[2],int(argv[3]),HOME/'training')
