"""New evaluation seeds, independent of all training seeds."""
import numpy as np
from datetime import datetime
from pathlib import Path
from time import sleep
import hashlib,os,json,sys
from sample import runone
from relax import HOME,MODES,load,state,NAMES
import analyze
LEVELS=('Early','Uniform','Release')
COUNT=16
def read(branch,recipe,r):
    t=HOME/'training'/(branch+'_'+recipe+'_'+str(r))
    with np.load(t/'training.npz') as f:
        p=f['path']
        if p.shape!=(33,len(NAMES)) or f['labels'].tolist()!=NAMES:raise ValueError(t)
        if not np.isfinite(p).all():raise ValueError(t)
        if (p[:17,1:11]!=0).any() or (recipe=='uniform' and (p[:,1:11]!=0).any()):raise ValueError(t)
    with np.load(t/'frozen.npz') as f:
        if not np.array_equal(f['early'],p[13:17].mean(0)):raise ValueError('early')
        if not np.array_equal(f['late'],p[-4:].mean(0)):raise ValueError('late')
    return p
def manifest(r):
    out=HOME/('test'+str(r))
    out.mkdir(exist_ok=True)
    vals={}
    for b in MODES:
        u=read(b,'uniform',r);s=read(b,'release',r)
        if not np.array_equal(u[:17],s[:17]):raise ValueError('common path')
        for label,p in zip(LEVELS,[u[13:17],u[-4:],s[-4:]]):
            vals[label+'_'+b]=p.mean(0).tolist()
    path=out/'manifest.json'
    content=json.dumps(dict(rep=r,labels=NAMES,states=vals),indent=2,allow_nan=False).encode()
    if path.exists() and path.read_bytes()!=content:raise ValueError('manifest changed')
    path.write_bytes(content)
    print(datetime.now(),r,hashlib.sha256(content).hexdigest(),flush=True)
    return vals,out
def main(r):
    vals,out=manifest(r)
    for i in range(COUNT):
        for l,level in enumerate(LEVELS):
            for j,b in enumerate(MODES):
                tag=level+'_'+b
                family=20000+1000*r+100*l+j
                runone(state(load(b,2),np.array(vals[tag])),tag,i,out,family)
                with np.load(out/f'{tag}_{i:03d}.npz') as f:
                    if int(f['seed_family'])!=family:raise ValueError('seed family')
    analyze.report(out,COUNT,LEVELS)
    print('validation complete',datetime.now(),r,flush=True)
if __name__=='__main__':
    for rep in range(2):main(rep)
