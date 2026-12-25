"""Cyclicity certificates for even kick counts. All arithmetic on residues is exact."""
import numpy as np
from scipy.sparse import csr_matrix
from threadpoolctl import threadpool_limits
from math import gcd
import sys
p=1009
def inverse(z):
    return pow(int(z)%p,-1,p)
assert all(p%d for d in range(2,32))

def orbit_tables(t):
    mask=(1<<t)-1
    def rot(x):return (x>>1)|((x&1)<<(t-1))
    def mirror(x):return int(f'{x:0{t}b}'[::-1],2)
    # All rotations of a word, with exponent.
    orbs={}
    for x in range(1<<t):
        if x.bit_count()>t//2+1 or x in orbs:continue
        a=x;rows=[]
        while a not in orbs:
            orbs[a]=(x,len(rows));rows.append(a);a=rot(a)
    blocks={}
    for a,(x,i) in orbs.items():
        if i:continue
        r=rot(x);d=1
        while r!=x:d+=1;r=rot(r)
        blocks[x]=(d,(x.bit_count(),((x^rot(x)).bit_count()//2)%2),orbs[mirror(x)])
    return mask,orbs,blocks

def graph(t,k,s,tables):
    mask,orbs,blocks=tables
    z=next(z for z in range(2,p) if pow(z,t,p)==1 and all(pow(z,i,p)!=1 for i in range(1,t)))
    w=pow(z,k,p)
    phase=[pow(w,i,p) for i in range(t)]
    reps={};index={}
    for x,(d,b,(y,i)) in blocks.items():
        if phase[d%t]!=1:continue
        if s and (y<x or (x==y and s%p!=phase[i])):continue
        reps.setdefault(b,[]);j=len(reps[b]);reps[b].append(x)
        index[x]=(j,1)
        if s:index[y]=(j,(s*phase[i])%p)
    # right action on row vectors obtained by evaluating at output representatives
    dim={b:len(v) for b,v in reps.items() if b[0]<=t//2}
    triples={}
    for dest in dim:
        for h,x in enumerate(reps[dest]):
            for bit in range(t):
                y=x^(1<<bit)
                if y.bit_count()>t//2:y^=mask
                a,r=orbs[y]
                if a not in index:continue
                b=blocks[a][1]
                j,c=index[a]
                # the high-weight edge, if folded, must stay separate
                typ=int((x^(1<<bit)).bit_count()>t//2)
                triples.setdefault((b,dest,typ),[]).append((h,j,(c*phase[r])%p))
            if dest[0]==t//2:
                a,r=orbs[mask^x]
                assert a in index
                j,c=index[a]
                triples.setdefault((dest,dest,2),[]).append((h,j,(c*phase[r])%p))
    edges={b:[] for b in dim}
    for (b,dest,typ),lst in triples.items():
        i,j,v=zip(*lst)
        edges[b].append((dest,csr_matrix((np.array(v,dtype=float),(i,j)),shape=(dim[dest],dim[b]))))
    return dim,edges

def mod(x):
    return x-p*np.rint(x/p)

def reduce(a,cols,rows):
    return mod(a-a[:,cols]@rows) if len(cols) else mod(a)

def rref(a):
    # Divide and conquer row reduction. Pivot columns need not be sorted.
    if a.size>0 and not a.any():return [],a[:0]
    if len(a)<18:
        v=[];l=0
        for j in range(len(a)):
            hits=np.flatnonzero(a[j])
            if not len(hits):continue
            i=hits[0];v.append(i)
            row=(a[j]*inverse(a[j,i]))%p
            a=mod(a-a[:,i,None]*row)
            a[l]=row;l+=1
        return v,a[:l]
    m=len(a)//2
    c,x=rref(a[:m])
    d,y=rref(reduce(a[m:],c,x))
    return c+d,np.vstack((reduce(x,d,y),y))

def compressed(b,dim,edges):
    n=dim[b]
    if n==1:return 1
    # Span of loops from b to itself up to length 6.
    frontier=[(b,np.eye(n))];loops=[np.eye(n)]
    for _ in range(6):
        frontier=[(dest,(mat@h)%p) for source,h in frontier for dest,mat in edges[source]]
        loops.extend(h for dest,h in frontier if dest==b)
        _,rows=rref(np.array(loops).reshape(-1,n*n))
        if len(rows)==n*n:return n*n
    # Generate the associative algebra by repeated left products.
    generators=rows.reshape(-1,n,n)
    while True:
        old=len(rows)
        stack=[rows]+[(h@rows.reshape(-1,n,n)).reshape(-1,n*n)%p for h in generators]
        _,rows=rref(np.vstack(stack))
        if len(rows)==old or len(rows)==n*n:return len(rows)

def reach(seed,dim,edges):
    basis={b:([],np.zeros((0,n))) for b,n in dim.items()}
    pending={seed:[np.eye(dim[seed])]}
    while pending:
        batch=pending;pending={}
        for b,inputs in batch.items():
            c,h=basis[b]
            if len(c)==dim[b]:continue
            x=np.vstack(inputs)
            rest=np.ones(dim[b],dtype=bool)
            rest[c]=False
            r=np.flatnonzero(rest)
            a=x[:,r]
            if c:a=mod(a-x[:,c]@h[:,r])
            d,v=rref(a)
            if not d:continue
            y=np.zeros((len(d),dim[b]))
            y[:,r]=v
            d=list(r[d])
            basis[b]=(c+d,np.vstack((reduce(h,d,y),y)))
            for dest,mat in edges[b]:
                if len(basis[dest][0])<dim[dest]:
                    pending.setdefault(dest,[]).append(mod((mat@y.T).T))
    return {b:n-len(basis[b][0]) for b,n in dim.items() if n!=len(basis[b][0])}

def certify(t):
    H=t//2;tables=orbit_tables(t)
    total=0
    for k,s in [(0,1),(0,-1)]+[(j,0) for j in range(1,H)]+[(H,1),(H,-1)]:
        dim,edges=graph(t,k,s,tables)
        size=sum((1 if b[0]==H else 2)*n for b,n in dim.items())
        total+=size*(1 if s else 2)
        if s==0 and gcd(k,t)!=k:continue  # Galois conjugate
        seed=(2,1) if (k,s)==(H,1) else min(dim)
        assert any(dim.get((j,0),0)!=dim.get((j,1),0) for j in range(H))
        a=compressed(seed,dim,edges)
        defect=reach(seed,dim,edges)
        print(t,k,s,size,seed,dim[seed],a,defect,flush=True)
        assert a==dim[seed]**2
        assert defect==({(H,1):1} if (k,s)==(H,(-1)**H) else {})
    assert total==2**t
    print('t',t,'+1',2*t+1,'-1',0,flush=True)

if __name__=='__main__':
    with threadpool_limits(limits=1):
        for t in (list(map(int,sys.argv[1:])) or [12,14,16,18]):certify(t)
