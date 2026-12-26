"""Finite rings with the real HI(Z5) associator and translation-resolved gap tests."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
from math import sqrt
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

d=(5+sqrt(29))/2
x=(7-sqrt(29))/5
def real_roots(p):
    return sorted(t.real for t in np.roots(p) if abs(t.imag)<1.e-8)
a,b,c,e=real_roots([625,-1375,1275,245,-654,152,75,-29,-1])
_,j,_,k=real_roots([25,-15,-9,7,-1])
F=np.array([[x,a,c,b,e],[a,e,j,k,j],[c,j,b,k,k],[b,k,k,c,j],[e,j,k,j,a]])

D=np.zeros((10,10),dtype=int)
D[:5,:5]=1
D[:5,5:]=D[5:,:5]=np.eye(5,dtype=int)
for z in range(5):
    M=np.array([[F[z,(i+t)%5] for t in range(5)] for i in range(5)])
    if z==0:
        M=np.block([[M,np.ones((5,1))/sqrt(d)],[np.ones((1,5))/sqrt(d),np.array([[1/d]])]])
    assert np.linalg.norm(M@M.T-np.eye(len(M)))<1.e-12

def shift(w,s):
    return w//5*5+(w%5+s)%5

def normkey(w,powers):
    return shift(w,-(w[:,0:1]%5))@powers

def reps(L):
    # Enumerate all words with first label rho, before the translation reduction.
    w=np.array([[0]],dtype=np.int8)
    for r in range(1,L):
        i,j=np.nonzero(D[w[:,-1]])
        w=np.column_stack([w[i],j.astype(np.int8)])
    w=w[D[0,w[:,-1]]==1]
    powers=10**np.arange(L-1,-1,-1,dtype=np.int64)
    keep=w@powers
    for t in range(1,L):
        mask=keep<=normkey(np.roll(w,t,axis=1),powers)
        keep,w=keep[mask],w[mask]
    period=np.full(len(w),L,dtype=int)
    stabilizer=np.zeros(len(w),dtype=int)
    table=[]
    for t in range(L):
        wt=np.roll(w,t,axis=1)
        k=normkey(wt,powers)
        if t:
            mask=(period==L)&(k==keep)
            period[mask]=t
            stabilizer[mask]=(-wt[mask,0])%5
        jj=np.flatnonzero(t<period)
        table.append(np.stack([k[jj],jj,wt[jj,0]%5,np.full(len(jj),t)]))
    table=np.concatenate(table,axis=1)
    assert 5*len(table[0])==np.trace(np.linalg.matrix_power(D,L))
    keys,ix=np.unique(table[0],return_index=True)
    assert len(ix)==len(keys)
    return w,period,stabilizer,powers,table[:,ix]

def transitions(L):
    w,p,s,powers,tab=reps(L)
    out=[]
    def add(ii,u,r,val):
        k=normkey(u,powers)
        kk=np.searchsorted(tab[0],k)
        assert np.all(tab[0,kk]==k)
        jj,sh,t=tab[1:,kk]
        a=(u[:,0]%5-sh)%5
        out.append((np.stack([jj,ii,t,a,np.full(len(ii),r)]).astype(np.int32),-val*np.sqrt(p[ii]/p[jj])))
    for r in range(L):
        l,i,h=w[:,r-1],w[:,r],w[:,(r+1)%L]
        sel=np.flatnonzero(((l>=5)^(h>=5))&(l%5==h%5))
        add(sel,w[sel],r,np.ones(len(sel)))
        for y in range(6):
            ii=np.flatnonzero((l<5)&(h<5)&((y!=5)|(h==l)))
            z=(h[ii]-l[ii])%5
            m=i[ii]
            old=np.where(m==5+l[ii],1/sqrt(d),F[z,(m-l[ii])%5])
            u=w[ii].copy()
            u[:,r]=(y+l[ii])%5 if y!=5 else 5+l[ii]
            val=old*(F[z,y] if y!=5 else 1/sqrt(d))
            add(ii,u,r,val)
    return w,p,s,np.concatenate([a for a,b in out],axis=1),np.concatenate([b for a,b in out])

def sector(data,m,Q=0):
    # ket phases negative, U (right shift) eigenvalue exp(2 pi i m/L)
    w,p,s,(jj,ii,t,a,r),val=data
    L=w.shape[1]
    keep=(5*m*p+Q*L*s)%(5*L)==0
    if m or Q:
        phase=(5*m*t+Q*L*a)%(5*L)
        val=val*np.exp(2j*np.pi*np.arange(5*L)/(5*L))[phase]
    A=coo_matrix((val,(jj,ii)),shape=(len(w),len(w))).tocsr()[keep,:][:,keep]
    assert np.max(np.abs((A-A.T.conjugate()).data),initial=0)<1.e-11
    return A,keep

def low(A,k=4):
    rng=np.random.default_rng(31072026)
    if len(A.data)<10000:
        e,v=np.linalg.eigh(A.toarray())
    else:
        e,v=eigsh(A,k=k,which='SA',tol=1.e-11,v0=rng.standard_normal(A.shape[0]))
    ix=np.argsort(e)[:k]
    e,v=e[ix],v[:,ix]
    assert np.max(np.linalg.norm(A@v-v*e,axis=0))<1.e-8
    return e,v

def entropy(L,data,v):
    w,p,s,*_=data
    v=np.real_if_close(v)/np.sqrt(5*p)
    words=[]
    coef=[]
    for t in range(L):
        u=np.roll(w[p>t],t,axis=1)
        words.append(shift(u,-(u[:,0:1]%5)))
        coef.append(v[p>t])
    w=np.concatenate(words)
    v=np.concatenate(coef)
    assert abs(5*np.vdot(v,v)-1)<1.e-10
    for l in range(1,L//2+1):
        a,ix=np.unique(w[:,:l]@(10**np.arange(l)),return_inverse=True)
        b,jx=np.unique(normkey(w[:,l:],10**np.arange(L-l)),return_inverse=True)
        s=w[:,l]%5
        z=[]
        for k in (0,1,2):
            M=coo_matrix((v*np.exp(2j*np.pi*k*s/5),(ix,jx)),shape=(len(a),len(b))).tocsr()
            mu=np.linalg.eigvalsh((M@M.conj().T).toarray())
            z.extend([mu]*(1+(k!=0)))
        y=np.concatenate(z)
        assert abs(y.sum()-1)<1.e-10 and min(y)>-1.e-12
        y=y[y>1.e-14]
        print('L',L,'ell',l,'entropy',round(float(-y@np.log(y)),7))

def all_paths(L):
    w=np.arange(10)[:,None]
    for r in range(1,L):
        i,j=np.nonzero(D[w[:,-1]])
        w=np.column_stack([w[i],j])
    return w[D[w[:,0],w[:,-1]]==1]
def mpo_check(L):
    w=all_paths(L)
    n=len(w)
    R=np.ones((n,n))
    H=np.zeros_like(R)
    for r in range(L):
        # Column x, row y
        b=w[None,:,r]
        f=w[None,:,(r+1)%L]
        l=w[None,:,r-1]
        u=w[:,None,r]
        z=w[:,None,(r+1)%L]
        mask=np.where(b>=5,u==(-b)%5,(u<5)|(u==5+(-b)%5))
        V=F[(z+b)%5,(u+f)%5]
        special=(u>=5).astype(int)+(f>=5).astype(int)
        M=np.where((b>=5)|(z>=5),1,np.where(special==0,V,d**(-.5*special)))
        R*=M*mask
        same=np.all(np.delete(w,r,axis=1)[:,None,:]==np.delete(w,r,axis=1)[None,:,:],axis=2)
        def factor(v):
            return np.where(v>=5,1/sqrt(d),F[(f-l)%5,(v-l)%5])
        val=np.where((l<5)&(f<5),factor(b)*factor(u),((l>=5)^(f>=5))&(l%5==f%5))
        H-=same*val
    P=np.all(w[:,None,:]==shift(w,1)[None,:,:],axis=2).astype(float)
    T=np.all(w[:,None,:]==np.roll(w,1,axis=1)[None,:,:],axis=2).astype(float)
    for A in (R-R.T,R@R-np.eye(n)-sum(np.linalg.matrix_power(P,t) for t in range(5))@R, R@H-H@R, P@R-R@P.T, T@R-R@T):
        assert np.max(abs(A))<1.e-11
    return np.linalg.eigvalsh(H)

def probe(data,m,mask,V):
    # Evaluate one row of R without building the dense defect matrix.
    w,p,s,*_=data
    L=w.shape[1]
    full=np.zeros((len(w),V.shape[1]),complex)
    full[mask]=V
    full/=np.sqrt(5*p[:,None])
    signs=[]
    candidates=np.flatnonzero(((w>=5).sum(axis=1)>=max(1,L//3-1)))
    for j in range(V.shape[1]):
        q=candidates[np.argmax(abs(full[candidates,j]))]
        y=w[q].astype(int)
        z=np.roll(y,-1)
        ev=0
        for t in range(L):
            i=np.flatnonzero(p>t)
            b=np.roll(w[i].astype(int),t,axis=1)
            fixed=y>=5
            h=(-b[:,np.flatnonzero(fixed)[0]]-y[np.flatnonzero(fixed)[0]])%5
            b=shift(b,h[:,None])
            keep=(((y+b)%5==0)&(b<5)|((b<5)&(y<5))|((y<5)&((y+b)%5==0))).all(axis=1)
            b=b[keep];i=i[keep]
            f=np.roll(b,-1,axis=1)
            M=F[(z+b)%5,(y+f)%5]
            special=(y>=5).astype(int)+(f>=5).astype(int)
            M=np.where((b>=5)|(z>=5),1,np.where(special==0,M,d**(-.5*special)))
            ev+=(np.prod(M,axis=1)@full[i,j])*np.exp(-2j*np.pi*m*t/L)
        ratio=ev/full[q,j]
        assert abs(full[q,j])>1.e-7
        assert min(abs(ratio-d),abs(ratio+1/d))<1.e-6
        signs.append('+' if ratio.real>0 else '-')
    return ''.join(signs)

def nimreps():
    # Find the possible rows indexed by i+j in each moving diagonal block.
    import itertools
    for u in (1,5):
        for v in (1,5):
            if u>v: continue
            sol=[]
            for q in range(6):
                x2=1+q*(5-q)
                if u==v:
                    if int(sqrt(x2))**2!=x2:continue
                    if q>2:continue
                elif x2!=5:continue
                sol.append(q)
            print('orbit sizes',u,v,'first diagonal sums',sol)
    for q in (1,4,5):
        count=0
        for a in itertools.combinations_with_replacement(range(5),q):
            h=np.bincount(a,minlength=5)
            R=h[(np.arange(5)[:,None]+np.arange(5)[None,:])%5]
            target=np.eye(5)+(q-1)*np.ones((5,5)) if q<5 else 5*np.ones((5,5))
            if np.array_equal(R@R,target):
                count+=1
                assert h.max()-h.min()==(q<5)
        assert count==(5 if q<5 else 1)
        print('row sum',q,'permitted rows',count)

def moving(L):
    data=transitions(L)
    n=len(data[0])
    print('L',L,'physical dimension',np.trace(np.linalg.matrix_power(D,L)),'orbits',n)
    es={}
    dims=0
    for Q in (0,1,2):
        for m in range(L//2+1):
            A,mask=sector(data,m,Q)
            dims+=A.shape[0]*(1 if Q==0 else 2)*(1 if m==0 or m*2==L else 2)
            nev=7 if L>=6 and Q==0 and m in (0,L//3) else (2 if Q==m==0 else 1)
            e,v=low(A,nev)
            if Q==m==0:
                E=e[0]; g=v[:,0]
                print('ground candidate',round(float(E),8),'neutral zero-momentum gap',round(float(e[1]-E),8))
            if nev==7:
                assert np.min(np.diff(e))>1.e-7
                print('neutral',m,probe(data,m,mask,v[:,:6]),'first six',*(format(z-E,'.7f') for z in e[:6]))
            es[Q,m]=float(e[0]-E)
        print('Q',Q,'gaps by m',*(format(z,'.7f') for (q,m),z in es.items() if q==Q),flush=True)
    assert dims==np.trace(np.linalg.matrix_power(D,L))
    assert min(es.values())>=-1.e-8
    entropy(L,data,g)
    if L==3:assert abs(mpo_check(L)[0]-E)<1.e-10
    return E
nimreps()
mainE={L:moving(L) for L in (3,6,9)}

def off_multiple(L):
    data=transitions(L)
    values=[]
    for Q in (0,1,2):
        for m in range(L//2+1):
            A,_=sector(data,m,Q)
            e,v=low(A,1)
            values.append((float(e[0]),Q,m))
    values.sort()
    E,Q,m=values[0]
    assert Q==2 and m==0
    print('off multiple',L,'ground charge pair',Q,'momentum index',m,'E',format(E,'.8f'),
          'next sector',format(values[1][0]-E,'.8f'))
    if L==4:
        # Compare all 735 levels to the unreduced basis, including multiplicities.
        raw=[]
        for Q in range(5):
            for m in range(L):
                A,_=sector(data,m,Q)
                raw.extend(np.linalg.eigvalsh(A.toarray()))
        assert np.max(np.abs(np.sort(raw)-mpo_check(L)))<1.e-10
        print('full path and sector spectra agree at L=4 for',len(raw),'levels')
    return E

energies={L:off_multiple(L) for L in (4,5,7,8)}
for l,r in [(6,9),(3,6)]:
    bulk=(r*mainE[r]-l*mainE[l])/(r*r-l*l)
    A=bulk*l*l-l*mainE[l]
    ratios=[(L*E-L*L*bulk+A)/(12*A) for L,E in energies.items()]
    print('anchor rings',l,r,'cv',format(6*A/np.pi,'.6f'),'twist ratios',*(format(z,'.6f') for z in ratios))
