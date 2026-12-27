"""Single physical bond, real positive Laplace frequencies. No momentum quadrature."""
import os
for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key]='1'
import sys
from fractions import Fraction as F
from collections import namedtuple
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import cg,LinearOperator
Q=2**28
H=64
Group=namedtuple('Group','reps wt par row sign')
def swap(x):
    return ((x&0x55555555)<<1)|((x&0x2aaaaaaa)>>1)
def reverse(x,n):
    y=np.zeros_like(x)
    for j in range(n):y=(y<<2)|((x>>(2*j))&3)
    return y
def groups(n):
    u=np.arange(4**(n-2) if n>1 else 0,4**(n-1),dtype=np.int32)
    low=np.full(len(u),3,dtype=np.int32)
    for b in range(0,2*(n-1),2):low^=(u>>b)&3
    x=(4*u+low)[low!=0]
    y=swap(x)
    parity=np.ones(len(x),dtype=np.int8)
    for b in range(0,2*n,2):parity[((x>>b)&3)!=0]*=-1
    for center in ((False,True) if n%2==0 else (False,)):
        rep=np.minimum(x,y)
        valid=(x!=y)|(parity==-1)
        wt=4-2*(x==y)
        if center:
            r=reverse(x,n)
            rs=swap(r)
            rep=np.minimum(rep,np.minimum(r,rs))
            valid&=(x!=r)&((x!=rs)|(parity==1))
            wt[x==rs]=2
        keep=valid&(rep==x)
        table=np.full(4**(n-1),-1,dtype=np.int32)
        signs=np.zeros(len(table),dtype=np.int8)
        table[x[keep]>>2]=np.arange(keep.sum(),dtype=np.int32)
        table[x[valid]>>2]=table[rep[valid]>>2]
        sig=np.where(x==rep,1,-parity)
        if center:sig=np.where(r==rep,-1,np.where(rs==rep,parity,sig))
        signs[x[valid]>>2]=sig[valid]
        assert np.all(table[x[valid]>>2]>=0)
        yield center,Group(x[keep],wt[keep].astype(np.int8),parity[keep],table,signs)
def make(M,u,R):
    assert 4<=M<=12 and M%2==0 and R%2==0 and M<=R<=128 and 1<=u<=8 and u+1<M
    groupset={};offset={};wts=[];pars=[];edge=[];N=0
    for n in range(1,M+1):
        for center,g in groups(n):groupset[n,center]=g
        size=R if n<=u+1 else M
        for p in range(n-size,1,2):
            g=groupset[n,p==0]
            offset[n,p]=N
            wts.append(g.wt);pars.append(g.par)
            bound=R if n<=u else M
            e=int(n-p==bound)+int(n+p==bound)
            edge.append(np.full(len(g.reps),e,dtype=np.int8))
            N+=len(g.reps)
    print('basis central',M,'mobile length',u,'outer sites',R,'rows',N,flush=True)
    irows=[];icols=[];data=[]
    for (n,p),off in offset.items():
        if n==u+1 and n-p>M:continue # extra output only
        g=groupset[n,p==0]
        w=g.reps
        for b in range(-1,n):
            if b==-1 and n-p==(R if n<=u else M):continue
            if b==n-1 and n+p==(R if n<=u else M):continue
            x=(w>>(2*b))&3 if b>=0 else np.zeros_like(w)
            y=(w>>(2*(b+1)))&3
            for a in (1,2,3):
                ax=(x!=0)&(x!=a);ay=(y!=0)&(y!=a)
                j=np.flatnonzero(ax^ay).astype(np.int32)
                if not len(j):continue
                active=np.where(ax[j],x[j],y[j])
                m=np.where((active-a)%3==1,-1,1).astype(np.int8)
                z=((w[j]<<2)^(5*a)) if b==-1 else (w[j]^((5*a)<<(2*b)))
                ends=[]
                if b==-1:ends=[(n+1,p-1,z,j,m)]
                elif b==n-1:ends=[(n+1,p+1,z,j,m)]
                else:
                    left=(z&3)==0
                    right=z<4**(n-1)
                    assert not (left&right).any()
                    if left.any():ends.append((n-1,p+1,z[left]>>2,j[left],m[left]))
                    if right.any():ends.append((n-1,p-1,z[right],j[right],m[right]))
                    mid=~(left|right)
                    if mid.any():ends.append((n,p,z[mid],j[mid],m[mid]))
                for size,where,out,col,sg in ends:
                    if where>0:out=reverse(out,size);where=-where;sg=-sg
                    h=groupset[size,where==0]
                    i=h.row[out>>2]
                    allowed=i>=0
                    irows.append(offset[size,where]+i[allowed])
                    icols.append(off+col[allowed])
                    data.append((sg*h.sign[out>>2]*g.wt[col])[allowed])
    i=np.concatenate(irows);j=np.concatenate(icols);v=np.concatenate(data)
    del irows,icols,data
    C=coo_matrix((v.astype(np.int32),(i,j)),shape=(N,N)).tocsr()
    del i,j,v
    C.eliminate_zeros()
    wt=np.concatenate(wts).astype(np.int64)
    par=np.concatenate(pars)
    ends=np.concatenate(edge)
    jj=np.zeros(N,dtype=np.int64)
    f=groupset[2,True]
    for w,sig in ((9,1),(6,-1)):
        ii=offset[2,0]+f.row[w>>2]
        assert f.reps[f.row[w>>2]] in (6,9) and wt[ii]==2
        assert jj[ii] in (0,sig*f.sign[w>>2])
        jj[ii]=sig*f.sign[w>>2]
    assert (wt*jj**2).sum()==2 and (wt<=4).all()
    assert np.diff(C.indptr).max()<=3*(M+2)
    assert abs(C.data).max()<=16
    assert np.all(C.data%np.repeat(wt,np.diff(C.indptr))==0)
    active=np.zeros(N,dtype=bool)
    for (n,p),off in offset.items():
        if n<=u or n-p<=M:active[off:off+len(groupset[n,p==0].reps)]=True
    del groupset
    inner=C[active,:][:,active]
    assert (inner+inner.T).nnz==0
    del inner
    assert not C[:,~active].nnz
    assert not (C[par>0,:][:,par>0].nnz or C[par<0,:][:,par<0].nnz)
    return C,wt,par,ends,jj
def exactnorm(v,w):
    # 18-bit chunks, each reduction is below 4*2^36*N
    assert len(v)<2**24 and abs(v).max()<2**53 and 0<=w.min()<=w.max()<=8
    y=[v&262143,(v>>18)&262143,v>>36]
    return sum(int((p*q*w).sum())<<(18*(i+j)) for i,p in enumerate(y) for j,q in enumerate(y))
def bounds(M,u,R,params):
    C,w,par,e,j=make(M,u,R)
    S=C.astype(float)
    S.data*=np.repeat(.5/np.sqrt(w),np.diff(S.indptr))
    S.data/=np.sqrt(w)[S.indices]
    J=j*.25*np.sqrt(w)
    diag=np.bincount(S.indices,weights=S.data**2,minlength=len(w))+.5*e
    for s in params:
        k=int(H*s)
        assert 1<=k<=H and H*s==k
        d=float(s*s)+.5*e
        op=LinearOperator(S.shape,matvec=lambda v:d*v+S.T@(S@v),dtype=float)
        prec=LinearOperator(S.shape,matvec=lambda v:v/(diag+float(s*s)),dtype=float)
        v,info=cg(op,float(s)*J+S.T@J,M=prec,rtol=5e-7,atol=1e-12,maxiter=650)
        assert np.max(abs(v))<40
        x=np.rint(Q*v/np.sqrt(w)).astype(np.int64)
        assert abs(x).max()<=40*Q
        b=C@x
        assert not (b%w).any()
        # squared norms of residuals separated by parity
        r=H*Q//4*j-k*x
        z=H*Q//4*j-H//2*(b//w)
        p=exactnorm(r,w*(par==1))+exactnorm(z,w*(par==-1))+exactnorm(x,e*w*(par==1))*(H**2//2)
        q=exactnorm(z,w*(par==1))+exactnorm(r,w*(par==-1))+exactnorm(x,e*w*(par==-1))*(H**2//2)
        lower=F(1,8)-F(p,(H*Q)**2)
        upper=F(q,(H*Q)**2)
        assert 0<lower<upper<F(1,8)
        print('s',s,'m',lower,upper,'status',info,flush=True)
        yield s,lower,upper
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    M,u,R=map(int,sys.argv[1:4])
    list(bounds(M,u,R,list(map(F,sys.argv[4:]))))
