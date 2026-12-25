"""Local charge Gram matrices and integral positive-definiteness certificates."""
import os
for var in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[var]="1"
import numpy as np
import scipy.sparse as sp
import scipy.linalg as la
R=8
N=16
mask=(1<<N)-1
def words(r):
    return np.array([j for j in range(1<<r) if j&(j>>1)==0],dtype=np.int64)
def cyclic(x):return ((x&1)==0)|((x>>(N-1))==0)
def bit(x,k):return (x>>(k%N))&1
def flippable(x,k):return (bit(x,k-1)+bit(x,k+1))==0
def coupling(x,k):return 52-2*(bit(x,k-2)+bit(x,k+2))
def rotate(x):return (x>>1)|((x&1)<<(N-1))

def units():
    w=words(R)
    a,b=np.meshgrid(w,w)
    keep=((a|b)&1)>0
    a=a[keep]; b=b[keep]
    tail=words(N-R)<<R
    u=(tail[:,None]|a).ravel()
    v=(tail[:,None]|b).ravel()
    col=np.tile(np.arange(len(a)),len(tail))
    ok=cyclic(u)&cyclic(v)&((u&(u>>1))==0)&((v&(v>>1))==0)
    return len(a),u[ok],v[ok],col[ok],np.array([(int(i)^int(j)).bit_count()%2 for i,j in zip(a,b)])

def matrices(sign):
    D,u,v,col,parity=units()
    # Translate matrix units into orbit coordinates, including all rotations.
    # Weighting the Gram by the stabilizer divides out the common factor N.
    def orbit(x,y):
        m=(x<<N)|y
        phase=np.ones_like(x)
        period=np.full_like(x,N)
        a=x; b=y
        for j in range(1,N):
            a=rotate(a); b=rotate(b)
            now=(a<<N)|b
            phase[now<m]=sign**j
            np.minimum(m,now,out=m)
            same=(a==x)&(b==y)
            period[same]=np.minimum(period[same],j)
        if sign<0: phase[period%2!=0]=0
        return m,phase,N//period
    def gram(batch):
        labels,weights,cols=[],[],[]
        for x,y,j,t in batch:
            rows,phase,stab=orbit(x,y)
            labels.append((rows<<5)|stab)
            weights.append(t*phase)
            cols.append(j)
        unique,idx=np.unique(np.concatenate(labels),return_inverse=True)
        W=sp.csr_matrix((np.concatenate(weights),(idx,np.concatenate(cols))),shape=(len(unique),D))
        W.eliminate_zeros()
        return (W.T@W.multiply((unique&31)[:,None])).toarray()
    G=gram([(u,v,col,1)])
    def comm():
        for i in range(-2,R+2):
            for x,y,s in ((u,v,1),(v,u,-1)):
                k=flippable(x,i)
                xx=x[k]^(1<<(i%N)); yy=y[k]
                yield (xx,yy,col[k],s*coupling(x[k],i)) if s==1 else (yy,xx,col[k],s*coupling(x[k],i))
    B=gram(comm())
    scalar=np.zeros(D,dtype=np.int64)
    energy=np.zeros(D,dtype=np.int64)
    if sign==1:
        np.add.at(scalar,col,u==v)
        for i in range(R):
            k=(u^v)==(1<<i)
            np.add.at(energy,col[k],coupling(u[k],i))
    return G,B,scalar,energy,parity

def prove_positive(M):
    # Floating-point linear algebra only proposes X. Everything below the
    # cast is an exact certificate, independent of the proposal algorithm.
    t=4000000
    U=la.cholesky(M.astype(float))
    X=np.rint(t*la.solve_triangular(U,np.eye(len(M)))).astype(np.int64)
    assert np.abs(X).max()<200000 and np.abs(M).max()<10**8
    assert len(M)<1000 and np.array_equal(M,M.T)
    Y=M@X  # each sum of absolute products < 2*10^16
    assert int(np.abs(Y).max())*int(abs(X).sum(axis=0).max())<2**62
    Z=X.T@Y
    assert np.abs(Z).max()<2*t*t
    E=Z-t*t*np.eye(len(M),dtype=np.int64)
    # Python integers for the sum of squares
    assert sum(int(x)**2 for x in E.ravel())*4<t**4

if __name__=="__main__":
    print("periodic length",N,"projected span",R)
    for sign in (1,-1):
        G,B,s,e,par=matrices(sign)
        # Opposite flip parities are orthogonal.
        assert not np.any(G[par==0][:,par==1])
        assert not np.any(B[par==0][:,par==1])
        for a in (0,1):
            k=par==a
            b=B[k][:,k]; g=G[k][:,k]
            if sign>0:
                c=2
                if a==0:
                    # Include 4 I as a column. s holds tr(Q)/16 here.
                    assert sum(cyclic(words(N)))==2207
                    g=np.block([[g,4*s[k,None]],[4*s[None,k],np.array([[2207]])]])
                    b=np.pad(b,[(0,1),(0,1)])
                    sl=np.append(4*s[k],2207)
                    ep=np.append(e[k],0)
                else:
                    sl=4*s[k]; ep=e[k]
                M=25*b-c*c*g+np.outer(sl,sl)+np.outer(ep,ep)
                gap=str(c)+"/250"
            else:
                M=b-196*g
                gap="7/25"
            prove_positive(M)
            print("translation",sign,"parity",a,"columns",len(M),
                  "strict commutator bound",gap,"certificate passed")
