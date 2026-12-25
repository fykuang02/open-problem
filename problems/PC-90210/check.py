"""Pauli-word residual certificate. Requires Python, NumPy, Numba."""
import numpy as np
from numba import njit
if not __debug__:
    raise RuntimeError("Enable assertions")

@njit
def mirror(w):
    v=odd=0
    while w:
        v=4*v+w%4
        odd^=(w%4==2)
        w//=4
    return v,odd

@njit
def emit(w,c,idx,mat,count,nr):
    while w%4==0:
        w//=4
    v,odd=mirror(w)
    assert odd
    if v==w:
        return count,nr
    if v<w:
        w=v
        c=-c
    if w>=4**12:
        if w<3*4**12 or (w//4**11)%4 not in (1,2):
            w=mirror(w)[0]
        assert w>=3*4**12 and (w//4**11)%4 in (1,2)
        w=w%4**11+4**12
    w=(w//4)*3+(w%4)-1
    assert 0<=w<len(idx)
    if idx[w]<0:
        idx[w]=nr
        nr+=1
    assert count<len(mat)
    assert abs(c) in (4000,5600,3618) and nr<2**28
    mat[count]=idx[w]*8+(0 if c>0 else 1)+(0 if abs(c)==4000 else 2 if abs(c)==5600 else 4)
    return count+1,nr

@njit
def matrix(m):
    assert m==12
    idx=np.full(15*4**10,-1,np.int32)
    cols=0
    for w in range(1,4**m):
        if w%4==0 or (w>=4**11 and w%4!=3 and w<3*4**11): continue
        v,odd=mirror(w)
        if w<v and not odd:cols+=1
    mat=np.empty(cols*(3*m+1),np.int32)
    ptr=np.zeros(cols+1,np.int32)
    nc=nr=count=0
    for w in range(1,4**m):
        if w%4==0 or (w>=4**11 and w%4!=3 and w<3*4**11):continue
        v,odd=mirror(w)
        if v<=w or odd:continue
        d=1
        prev=0
        while d<=w:
            j=(w//d)%4
            if j==2 or j==3:
                count,nr=emit(w^d,5600 if j==3 else -5600,idx,mat,count,nr)
            if j==1 or j==2:
                count,nr=emit(w^(3*d),-3618 if j==1 else 3618,idx,mat,count,nr)
            if (j in (1,2))!=(prev in (1,2)):
                q=j if j in (1,2) else prev
                count,nr=emit((4*(w^3)+3) if d==1 else (w^(3*d+3*(d//4))),4000 if q==2 else -4000,idx,mat,count,nr)
            prev=j
            d*=4
        if prev in (1,2):
            count,nr=emit(w^(3*d+3*(d//4)),4000 if prev==2 else -4000,idx,mat,count,nr)
        nc+=1
        ptr[nc]=count
    assert nc==cols and nr*8<2**31
    return ptr,mat[:count],nr,idx[8]

@njit
def step(ptr,mat,C,x,r,p,tmp,s_old):
    ss=0.
    for j in range(len(x)):
        g=0.
        for t in range(ptr[j],ptr[j+1]):
            code=mat[t]
            g+=C[code%8]*r[code//8]
        tmp[j]=g
        ss+=g*g
    beta=ss/s_old
    y=np.zeros(len(r))
    for j in range(len(x)):
        a=tmp[j]+beta*p[j]
        p[j]=a
        for t in range(ptr[j],ptr[j+1]):
            code=mat[t]
            y[code//8]+=C[code%8]*a
    yy=0.
    for t in range(len(y)):yy+=y[t]*y[t]
    alpha=ss/yy
    for j in range(len(x)):x[j]+=alpha*p[j]
    for j in range(len(y)):r[j]-=alpha*y[j]
    return ss
def solve(m,nsteps):
    ptr,mat,nr,base=matrix(m)
    print(m,len(ptr)-1,nr,len(mat),base,flush=True)
    C=np.array([4000,-4000,5600,-5600,3618,-3618],np.int64)
    x=np.zeros(len(ptr)-1)
    p=x.copy()
    tmp=x.copy()
    r=np.zeros(nr)
    r[base]=2800
    ss=1.
    for i in range(nsteps):
        ss=step(ptr,mat,C,x,r,p,tmp,ss)
    # No floating-point value enters the bound. Any integer x passing
    # these tests is a witness, independent of optimization or convergence.
    N=10**7
    assert max(abs(x))<.99
    X=np.rint(x*N).astype(np.int64)
    assert X.min()>=-N and X.max()<=N
    assert (5600*len(mat)+2800)*N < 2**63
    assert 0<=base<nr
    residual=certify(ptr,mat,C,X,nr,base,N)
    R=2*sum(int(a)**2 for a in residual)
    V=8000000*sum(int(a)**2 for a in X)
    Q=N*N*15112481
    print("integer quotients",R,V,"denominator",Q)
    assert 10000*R < 2452*Q and 100*V < 93*Q
    print("certified R < .2452, V < .93")

@njit
def certify(ptr,mat,C,X,nr,base,N):
    out=np.zeros(nr,np.int64)
    out[base]=2800*N
    for j in range(len(X)):
        for t in range(ptr[j],ptr[j+1]):
            code=mat[t]
            assert 0<=code//8<nr and code%8<6
            out[code//8]-=C[code%8]*X[j]
    return out

solve(12,225)
