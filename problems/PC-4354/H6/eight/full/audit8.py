"""Independent direct CAR audit of the signed generator matrices on 8 sites.

Optional, uses NumPy and SciPy for exact, bounded int64 sparse operations.
The primary certificate verify8.py needs neither package.
"""
from s3 import sectors,BASIS,matrices,require,R_DEN
from collections import defaultdict
from functools import lru_cache
import numpy as np
from scipy.sparse import csr_matrix,block_diag,eye

def mat(d,n,m):
    if not d:return csr_matrix((n,m),dtype=np.int64)
    a,b=zip(*d.keys())
    return csr_matrix((np.array(list(d.values()),dtype=np.int64),(a,b)),shape=(n,m))

def norm(A):
    if not A.shape[0]:return 0
    return int(abs(A).sum(axis=1).max())

def mul(A,B):
    # Product row sums bound every accumulation. Between products the
    # displayed sums and small scalar factors total less than 2**20.
    require(A.dtype==np.int64 and B.dtype==np.int64 and norm(A)*norm(B)<2**40)
    return A@B

def restricted_op(basis,d,ref):
    n=len(basis)
    out={}
    for i,(l,r,x,y) in enumerate(basis):
        _,_,left,right=ref
        f=BASIS[left,l,(x>>2)&1,(y>>2)&1]
        g=BASIS[right,r,x>>3,y>>3]
        for (a,b),u in f.items():
            for (c,e),v in g.items():
                # Active modes of each spin precede the spectator modes.
                # Move active right v through all left spectator modes.
                sign=(-1)**((a.bit_count()-((x>>2)&1))*(x>>3)+(b.bit_count()-((y>>2)&1))*(y>>3))
                up=(x&3)+(a<<2)+(c<<5)
                dn=(y&3)+(b<<2)+(e<<5)
                out[d[(up<<8)+dn],i]=u*v*sign
    return mat(out,len(d),n)

def audit(i,j,groups):
    @lru_cache(None)
    def space(u,d):
        return {m:k for k,m in enumerate(
                (a<<8)+b for a in range(256) if a.bit_count()==u for b in range(256) if b.bit_count()==d)}
    d=space(i,j)
    n=len(d)
    e=[]
    metrics=[]
    allred=defaultdict(list)
    for ref,labels,norms in groups:
        e.append(restricted_op(labels,d,ref))
        metrics.extend(norms)
        for side,g in enumerate(matrices(ref,labels)):
            for name,A in g.items():
                allred[side,name].append(mat(A,len(labels),len(labels)))
    from scipy.sparse import hstack,diags
    E=hstack(e,format='csr')
    require((mul(E.T,E)-diags(metrics,dtype=np.int64)).nnz==0)
    @lru_cache(None)
    def red(side,name):return block_diag(allred[side,name],format='csr')
    @lru_cache(None)
    def erase(site,s,step=0):
        bit=site+8*(1-s)
        u=i+step*(1-s)
        dn=j+step*s
        src=space(u,dn)
        tgt=space(u-(1-s),dn-s)
        return mat({(tgt[m^(1<<bit)],k):(-1)**((m%(1<<bit)).bit_count())
                for m,k in src.items() if (m>>bit)&1},len(tgt),len(src))
    @lru_cache(None)
    def q(site,s,step=0):
        x=erase(site,s,step)
        return eye(x.shape[1],dtype=np.int64,format='csr')-2*mul(x.T,x)
    @lru_cache(None)
    def parity(k):return mul(q(k,0),q(k,1))
    def check(side,name,P,A=None):
        if A is None:A=red(side,name)
        require(P.dtype==np.int64 and A.dtype==np.int64)
        x=mul(P,E)-mul(E,A)
        if x.nnz:
            raise ArithmeticError(('CAR mismatch',i,j,side,name,x.nnz))
    for a in [0,1]:
        b=1-a
        cs=(2,3,4) if a==0 else (5,6,7)
        ds=(5,6,7) if a==0 else (2,3,4)
        Ua=(b,*cs); Ub=(a,*ds)
        def bond(left,right):
            X=sum(mul(erase(k,s).T,erase(l,s)) for s in [0,1] for k in left for l in right)
            return X+X.T
        check(a,'K',bond((a,),Ua))
        check(a,'H',2*bond((a,),(b,)))
        check(a,'X',2*parity(b))
        check(a,'Q',2*parity(a))
        check(a,'Y',4*bond(Ua,ds))
        check(a,'R',2*R_DEN*sum(parity(k) for k in cs))
        check(a,'V',2*R_DEN*sum(parity(k) for k in Ua))
        check(a,'G',bond(cs,ds)-3*bond((b,),ds))
        check(a,'G2',-12*bond((b,),ds))
        @lru_cache(None)
        def parts(s,step):
            # All opposite-spin matrices below are on the input sector,
            # hence fixed spin count even if s is a field on an adjacent sector.
            t=1-s
            op_site=lambda k:erase(k,s,step)
            op_sum=lambda sites:sum(op_site(k) for k in sites)
            def Y(k,U):
                # Opposite-spin fields on the s-shifted sector.
                u0=i+step*(1-s)
                d0=j+step*s
                def opposite_at(k):
                    bit=k+8*(1-t)
                    src=space(u0,d0)
                    tgt=space(u0-1+t,d0-t)
                    return mat({(tgt[m^(1<<bit)],k0):(-1)**((m%(1<<bit)).bit_count())
                        for m,k0 in src.items() if (m>>bit)&1},len(tgt),len(src))
                u=sum(opposite_at(l) for l in U)
                t0=opposite_at(k)
                F=2*(mul(u.T,t0)-mul(t0.T,u))
                Q=eye(t0.shape[1],dtype=np.int64,format='csr')-2*mul(t0.T,t0)
                return mul(op_site(k),F)+mul(op_sum(U),Q)
            def dressed(U):
                # Q opposite-spin parity commutes with this annihilator.
                src=space(i+step*(1-s),j+step*s)
                def Q(k):
                    bit=k+8*s
                    return diags([1-2*((m>>bit)&1) for m in src],shape=(len(src),len(src)),dtype=np.int64)
                if len(src)==0:return op_sum(U)
                return sum(mul(op_site(k),Q(k)) for k in U)
            return Y(a,Ua),Y(b,Ub),dressed(Ua),dressed(Ub),dressed((b,)),op_sum(cs)
        def diff(h,k):
            return sum(mul(parts(s,0)[h].T,parts(s,0)[k])-mul(parts(s,1)[k],parts(s,1)[h].T)
                       for s in [0,1])
        check(a,'diff',diff(0,1))
        check(a,'O1',diff(4,1))
        check(a,'O2',diff(5,1))
        def comm(A,B):return mul(A,B)-mul(B,A)
        Am=4*R_DEN*red(a,'O1')-comm(red(a,'R'),red(a,'O2'))
        check(a,'MIXED',4*R_DEN*diff(2,1),Am)
        J=red(a,'Y')+4*red(a,'K')
        Ad=-comm(red(a,'V'),comm(red(b,'V'),J))
        P=diff(2,3)
        check(a,'DRESSED',32*R_DEN**2*(P+P.T),Ad)
        parts.cache_clear()
    return n,E.shape[1]

if __name__=='__main__':
    require(R_DEN==9)
    counts=defaultdict(list)
    for sec,labels,norms in sectors():counts[sec[:2]].append((sec,labels,norms))
    total=retained=0
    for (i,j),groups in sorted(counts.items()):
        n,k=audit(i,j,groups)
        total+=n;retained+=k
    require(total==65536 and retained==30976)
    print('Direct 16-bit CAR passed in all',len(counts),'spin-count sectors and both orientations.')
    print('Physical space',total,'retained columns',retained,'including MIXED and DRESSED.')
