"""Real fixed-count Jastrow determinant states, with the input format of Huang #9337."""
import os
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
from pathlib import Path
import numpy as np
from dataclasses import dataclass
HOME=Path(__file__).resolve().parent
DATA=Path(os.environ.get('HUANG9_DATA',HOME.parent/'huang/data'))
MODES=('Stripe','dBCS','Coex')
def lattice(L):
    V=L*L
    x,y=np.indices((L,L)).reshape(2,V)
    dx=(x[:,None]-x)%L
    dy=(y[:,None]-y)%L
    d2=np.minimum(dx,L-dx)**2+np.minimum(dy,L-dy)**2
    nn=np.column_stack((((x+1)%L)*L+y,((x-1)%L)*L+y,x*L+(y+1)%L,x*L+(y-1)%L))
    return x,y,np.ascontiguousarray(nn),d2
@dataclass
class Model:
    L:int
    n:int
    F:np.ndarray
    h:np.ndarray
    W:np.ndarray
    nn:np.ndarray
    U:float=8.
    def log_j(self,sites):
        a=np.arange(self.L**2)
        return self.h[a,sites].sum()+.5*self.W[a[:,None],a,sites[:,None],sites].sum()
    def sign_log(self,pos):
        s,d=np.linalg.slogdet(self.F[np.ix_(*pos)])
        return s,d+self.log_j(occup(self.L**2,pos))
    def fields(self,sites):
        return np.ascontiguousarray(self.h+self.W[:,np.arange(len(sites)),:,sites].sum(axis=0))
def occup(V,pos):
    sites=np.zeros(V,np.int64)
    sites[pos[0]]+=1
    sites[pos[1]]+=2
    return sites
CHARGE=np.array([0.,1,1,2])
SPIN=np.array([0.,1,-1,0])
DOUB=np.array([0.,0,0,1])
HOLE=np.array([1.,0,0,0])
def jastrow(L,n,F,g0,gd,density,spin,U=8.):
    x,y,nn,d2=lattice(L)
    V=L*L
    shell=np.unique(d2,return_inverse=True)[1].reshape(V,V)
    h=np.tile(-g0*DOUB,(V,1))
    q=CHARGE-(2*n/V)
    W=np.zeros((V,V,4,4))
    for weight,a,b in [(density,q,q),(spin,SPIN,SPIN),([gd],DOUB,HOLE),([gd],HOLE,DOUB)]:
        v=np.zeros(shell.max()+1)
        v[1:1+len(weight)]=weight
        W-=v[shell][:,:,None,None]*np.outer(a,b)
    return Model(L,n,np.ascontiguousarray(F,dtype=float),h,W,nn,U)
def load(branch,level,custom=None):
    tag=f'L{level}_{branch}'
    entries=(DATA/'models'/('model_16x16_'+tag+'.txt')).read_text().split()
    if entries[:5]!=['HUBBARD_VMC_V1',branch,'16','16','112']:raise ValueError('model')
    L=16;V=L*L;n=112
    cap,nb,nc=int(entries[8]),int(entries[10]),int(entries[11])
    z=np.array(entries[12:],float)
    basis=z[:(1+nb)*V*V].reshape(1+nb,V,V)
    z=z[(1+nb)*V*V:]
    p=int(z[0]); spec=z[1:1+3*p].reshape(-1,3)
    w=(DATA/'weights'/('w_'+tag+'.txt')).read_text().split()
    if w[:5]!=['HUBBARD_VMC_WEIGHTS_V1',branch,'16','16','112']:raise ValueError('weights')
    t=np.array(w[9:],float) if custom is None else np.array(custom,float)
    s=np.unique(lattice(L)[3])[1:]
    nd,ns=(2,1) if level==1 else (len(s),int((s<=cap).sum()))
    b=2+nd+ns
    if len(t)!=b+nb+nc or len(t)!=int(w[8]):raise ValueError('layout')
    f=basis[0].copy()
    for a in range(nb):f+=basis[a+1]*t[b+a]
    if p:
        indices=spec[:,0].astype(int)
        if len(indices)!=len(np.unique(indices)):raise ValueError('duplicate')
        f.ravel()[indices]+=t[b+nb+spec[:,1].astype(int)]*spec[:,2]
    return jastrow(L,n,f,t[0],t[1],t[2:2+nd],t[2+nd:b])
