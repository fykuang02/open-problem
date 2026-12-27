"""Direct uncompressed small-chain comparison, including the two exterior sites."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import cutcert as c
from collections import defaultdict
import random
import numpy as np
def words(M,u,R):
    for n in range(1,M+1):
        z=dict(c.groups(n))
        for p in range(n-(R if n<=u+1 else M),1,2):
            for w in z[p==0].reps:
                yield (n<=u or n-p<=M),tuple([0]*((R+p-n)//2)+[int(w>>(2*b))&3 for b in range(n)]+[0]*((R-p-n)//2))
def action(vec):
    out=defaultdict(int)
    for raw,x in vec.items():
        for a in (1,2,3):
            for k in range(len(raw)-1):
                b,c=raw[k:k+2]
                if ((b not in (0,a))+(c not in (0,a)))!=1:continue
                z=b if b not in (0,a) else c
                sg=-1 if (a,z) in ((1,2),(2,3),(3,1)) else 1
                out[raw[:k]+(a^b,a^c)+raw[k+2:]]+=sg*x
    return out
def compare(M,u,R):
    C,wt,par,e,J=c.make(M,u,R)
    W=list(words(M,u,R))
    rng=random.Random(113)
    for degree in (-1,1):
        v=np.zeros(len(W),dtype=np.int64)
        raw={}
        for i,(on,w) in enumerate(W):
            if not on or par[i]!=degree:continue
            v[i]=rng.randint(-21,21)
            sw=tuple((0,2,1,3)[x] for x in w)
            s=-(-1)**w.count(3)
            for t,sign in ((w,1),(w[::-1],-1),(sw,s),(sw[::-1],-s)):
                z=(0,)+t+(0,)
                a=int(v[i])*sign
                assert z not in raw or raw[z]==a
                raw[z]=a
        b=action(raw)
        assert sum(x*x for x in raw.values())==c.exactnorm(v,wt)
        out=C@v
        assert not (out%wt).any()
        for t,(_,w) in enumerate(W):
            assert int(out[t]//wt[t])==b[(0,)+w+(0,)]
        assert sum(x*x for x in b.values())==c.exactnorm(out//wt,wt)+2*c.exactnorm(v,wt*e)
        for y,x in [(v,raw),(out//wt,b)]:
            z=(0,)*(R//2)
            assert int(np.dot(y,J*wt))==x.get(z+(1,2)+z,0)-x.get(z+(2,1)+z,0)
    print('Both parity sectors agree with Pauli multiplication on',R+2,'sites including boundary outputs')
if __name__=='__main__':
    assert __debug__
    compare(6,3,10)
    compare(8,4,12)
