"""Parse all F rows and form the orbit coefficients of the spectral polynomial."""
from pathlib import Path
import sys,os,json,time
os.environ['NUMBA_NUM_THREADS']='1'
sys.path.insert(0,str(Path(__file__).resolve().parent))
from window import scales,Counter,R,root,r0,np,require,permutations,product
from coeff import values
from green import key
from numba import njit
def orbit(k):
    return sorted({tuple(a*b for a,b in zip(p,s))for p in permutations(k)for s in product((-1,1),repeat=3)})
@njit
def collect(A,B,points,kind):
    # Base 2^24 digits. Keep each Gram contribution in two signed limbs.
    y=np.zeros((31,31,31,6),dtype=np.int64)
    z=np.zeros(6,dtype=np.int64)
    rows,cols=A.shape
    for i in range(rows):
        x1,x2,x3=points[i]
        for j in range(i,rows):
            y1,y2,y3=points[j]
            a=b=c=0
            for l in range(cols):
                a+=A[i,l]*A[j,l]
                b+=A[i,l]*B[j,l]+B[i,l]*A[j,l]
                c+=B[i,l]*B[j,l]
            if a==0 and b==0 and c==0:continue
            if kind==0:u=x1-y2;v=x2-y1
            else:u=x1+y1-kind%2;v=x2-y2
            w=x3-y3
            for offset in range(1+(kind==2)):
                factor=(1 if i==j else 2)*(1-2*offset)
                h,k,m=abs(u+offset),abs(v),abs(w)
                if h+k+m>30:raise ArithmeticError('spectral range')
                if h<k:h,k=k,h
                if k<m:k,m=m,k
                if h<k:h,k=k,h
                for t,r in enumerate((a,b,c)):
                    low=r&((1<<30)-1)
                    high=r>>30
                    y[h,k,m,t*2]+=factor*low
                    y[h,k,m,t*2+1]+=factor*high
                    if kind==1 and u==-1 and v==0 and w==0:
                        z[t*2]+=factor*low
                        z[t*2+1]+=factor*high
    return y,z
def combine(x):return sum((int(x[2*j])+(int(x[2*j+1])<<30))<<(24*j)for j in range(3))
def matrices():
    labels=[{}for _ in range(3)]
    vectors=[[]for _ in range(3)]
    n=0
    for row in values():
        if row[0]==b'ff':require(row[1:]==[b'30'])
        if row[0]!=b'F':continue
        k={b'diag':0,b'e':1,b'd':2}[row[1]]
        l=labels[k]
        rec=[x.rsplit(b':',1) for x in row[2:]]
        index=np.fromiter((l.setdefault(x,len(l))for x,v in rec),dtype=np.int32)
        data=np.fromiter((int(v)for x,v in rec),dtype=np.int64)
        require(len(index)==len(set(map(int,index)))>0)
        vectors[k].append((index,data))
        n+=len(index)
    require(n==5333191 and list(map(len,vectors))==[1107,805,705])
    for k,v in enumerate(vectors):
        pts=[tuple(map(int,s.split(b',')))for s in labels[k]]
        require(len(pts)==len(set(pts))<8192)
        require(all(len(x)==3 and max(map(abs,x))<=1000 and x[0]>=(0 if k else x[1])for x in pts))
        M=np.zeros((len(pts),len(v)),dtype=np.int64)
        for j,(i,a)in enumerate(v):M[i,j]=a
        require(M.min()>-(1<<48) and M.max()<1<<48)
        yield k,np.asarray(pts,dtype=np.int64),M
def F():
    out=Counter()
    c0=0;t=time.perf_counter()
    for k,pts,M in matrices():
        print('F',k,M.shape,'max',int(abs(M).max()),flush=True)
        vals,chi=collect(M% (1<<24),M>>24,pts,k)
        c0+=combine(chi)
        s=0
        for z in zip(*np.nonzero(np.any(vals!=0,axis=3))):
            v=combine(vals[z])
            out[tuple(map(int,z))]+=v
            s+=v
        require(s==(0 if k==2 else sum(int(x)**2 for x in M.sum(axis=0))))
        if k==1:require(combine(chi)==sum(int(x)**2 for r in M[pts[:,0]==0]for x in r))
        print('elapsed',round(time.perf_counter()-t,2),flush=True)
    return Counter({k:R(v,1<<60)for k,v in out.items()}),R(c0,1<<60)
def polynomial():
    out,chi=F()
    for row in values():
        if row[0]==b'P':
            k=tuple(map(int,row[1].split(b',')))
            out[k]+=R(len(orbit(k))*int(row[2]),1<<28)
    a=scales(r0)
    for j,shape,f in json.loads((root/'aggregates.json').read_text()):
        if len(shape)>2:continue
        t=(0,0,0)if not shape else key([x-y for x,y in zip(*shape)])
        out[t]+=sum(c*n for c,n in zip(a,f))/(1<<80)
    z={k:v for k,v in out.items()if v}
    require(max(map(sum,z))==30 and sum(z.values())>0)
    print('orbit keys',len(z),'P(0)',float(sum(z.values())),'chi',float(chi),'absolute sum',float(sum(map(abs,z.values()))),flush=True)
    return z,chi
def read():
    terms,c=json.loads((root/'spectral.json').read_text())
    return {tuple(k):R(v)for k,v in terms},R(c)
if __name__=='__main__':
    p,c=polynomial()
    (root/'spectral.json').write_text(json.dumps([sorted((k,str(v))for k,v in p.items()),str(c)]))
