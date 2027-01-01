"""Integer recomputation of the eight local inequalities for every control point."""
from algebra import *
from scipy.sparse import csr_matrix
S=1<<46
U=1<<80
def gram(x):
    # Use limbs small enough for signed 64-bit products in every dot product.
    n,r=x.shape
    req(x.dtype==np.int64 and r<=n<=400)
    if r==0:return np.zeros((n,n),object)
    m=max(abs(int(x.min())),abs(int(x.max())))
    if m*m*r<2**61:
        return (x@x.T).astype(object)
    req(m<2**50)
    h=x//(1<<25)
    l=x-(h<<25)
    req(max(int(abs(h).max()),int(abs(l).max()))<=2**25)
    a=h@h.T;b=h@l.T;c=l@l.T
    return (a.astype(object)<<50)+((b+b.T).astype(object)<<25)+c
def quant(x,k):
    y=np.rint(x*2.**k)
    req(np.all(np.isfinite(y)) and (not y.size or np.max(abs(y))<2**50))
    return y.astype(np.int64)
def gc(t):
    v,a=t
    # The rounded factors and skew entries define an entirely new test.
    Y=gram(quant(v,40))
    R=Y.copy()
    i,j=np.triu_indices(len(R),1)
    s=quant(a,50).astype(object)<<30
    R[i,j]+=s
    R[j,i]-=s
    return R,Y
def matrix(E,Y,j,k,B):
    l,r,m,n,u,v,b,grams=E
    ans=[]
    for w,(s,x) in enumerate(grams[j][k]):
        req(-40<=s<=0)
        A=gram(x.astype(np.int64))*((1<<(80+2*s))*B)
        z,g=gc(Y[l][j][k][w])
        if r<0:
            req(m==n and int(B*m)==B*m)
            g*=int(B*m);z*=B
        else:
            a,c=gc(Y[r][j][k][w])
            req(B%2==0 and int(B*n/2)==B*n/2 and int(B*m/2)==B*m/2)
            z=(z+a)*(B//2)
            g=g*int(B*n/2)+c*int(B*m/2)
        A[:len(z),:len(z)]+=(-g if w else g)
        ans.extend([A.ravel(),z.ravel()])
    return np.concatenate(ans)
def maps(t,n):
    out=[]
    for k in range(5):
        with np.load(tmp(k,t),allow_pickle=False) as z:
            a,b,v=z['i'],z['j'],z['v'].astype(np.int64)
            req(len(v)<=8000000 and max(int(v.max()),-int(v.min()))<2**20)
            M=csr_matrix((v,(a,b)),shape=(n,2*int(z['width'])))
            req(max(abs(M).sum(1).flat)<2**29)
            out.append(M)
    return out
def matmul(M,x):
    req(x.shape==(M.shape[1],) and x.dtype==object)
    y=np.zeros(M.shape[0],object);d=1
    for k in range(6):
        small=(x&((1<<31)-1)).astype(np.int64)
        y+=(M@small).astype(object)*d
        x=x>>31;d<<=31
        if x.min()>=-1 and x.max()<=0:
            y+=(M@x.astype(np.int64)).astype(object)*d
            return y
    raise ArithmeticError('dimension')
def target(t,i):return here/f'raw_{t}_{i}.npz'
def collect(t):
    nodes,weight,B,Z,E=parse(t)
    W=json.loads(words(t).read_bytes())
    M=maps(t,len(W))
    col=W.index([1,1])
    scale=2*math.lcm(*(v.denominator for e in E for v in e[2:4]),*(s.denominator for s in nodes))
    den=16*scale*U
    for i,e in enumerate(E):
        path=target(t,i)
        start=perf_counter()
        rows=[]
        for j,x in enumerate(nodes):
            y=sum(matmul(a,matrix(e,Z,j,k,scale)) for k,a in enumerate(M))
            req(int(den*x)==den*x)
            y[col]+=2*int(den*x)
            # floor to the common scale and pay one unit per coordinate later
            A=y//(den//S)
            req(den%S==0 and sum(abs(A))<2**59)
            rows.append(A.astype(np.int64))
        R=np.array(rows)
        np.savez(path,R=R)
        print(datetime.now(),t,i,'first',R[:,0].tolist()[:3],'max total',max(sum(abs(r)) for r in R),int(perf_counter()-start),flush=True)
if __name__=='__main__':
    for t in sys.argv[1:]:collect(t)
