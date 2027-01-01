"""Extract just the two low corner residuals in a portable integer format."""
from pathlib import Path
import sys
from datetime import datetime
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'h6'))
from extend import *
if __name__=='__main__':
    cf.quadrature()
    print('start',datetime.now(),flush=True)
    BL,ST,Q,full=load('c')
    proj=projection(full)
    del full
    for cell in [5,4]:
        z=np.load(root/'upstream'/'cert'/'c'/f'f_s{cell}.npz',allow_pickle=False)
        B=cf.ints(z,'eblocks',2).tolist()
        E=[cf.vectors(z,f'E{q}',BL[b]) for q,(b,_,_) in enumerate(B)]
        fg=factors(z,BL,B,E,t)
        v=tuple(F(int(x),1000) for x in z['vertices'][0])
        o,den,_=baseline(z,0,v,BL,ST,Q,proj,fg,True)
        print('corner',cell,'vacuum',-F(int(o[0]),den),'words',len(np.flatnonzero(o)),datetime.now(),flush=True)
        with gzip.open(base/f'corner{cell}.json.gz','wt',encoding='ascii') as f:
            json.dump(dict(den=int(den),terms=[(cf.mons[i],-int(o[i])) for i in np.flatnonzero(o)]),f)
