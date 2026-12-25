"""Independent check of every suffix and every blocked-mask inequality.
Runs against the unpacked submission. No changes to its files.
"""
from pathlib import Path
from numba import njit, set_num_threads, get_num_threads
import numpy as np
from itertools import product, permutations
from fractions import Fraction as Q
import sys, math, json
from time import monotonic
base=Path(__file__).resolve().parents[1]/'certificate/lower'
sys.path.insert(0,str(base))
import transfer, direct
axes=tuple((1-2*(k%2)) * np.eye(3,dtype=np.int64)[k//2] for k in range(6))
iso=np.array([[2*s[i//2]+(j[i//2]^(i%2)) for i in range(6)]
              for j in product(range(2),repeat=3) for s in permutations(range(3))],dtype=np.int64)
def reweight(q):
    W=np.zeros((64,6,5),dtype=np.int64)
    for b in range(1,64):
        if b&2: continue
        previous={x for x in range(1,6) if not (b & (1<<(x^1)))}
        for d in range(6):
            if not (b&(1<<d)): continue
            name='g'+min(str(u[d^1])+''.join(map(str,sorted(u[i] for i in previous))) for u in iso if u[0]==0)
            for j,c in enumerate("SAUTZ"):
                z=Q(q[name]-q['h'+c]-q['gamma'],10**12)
                # A second, independent enclosure using a positive Taylor series.
                x=abs(z)
                assert x<Q(1,8)
                p=sum(x**i/math.factorial(i) for i in range(18))
                t=x**18/math.factorial(18)/(1-x/19)
                low,high=(p,p+t) if z>=0 else (1/(p+t),1/p)
                a=math.ceil(low*10**9)
                assert a>=high*10**9
                W[b,d,j]=a
    W[63]=10**9
    return W

@njit(boundscheck=True)
def inspect_every_arc(arcs,U,W,coords,threshold):
    # Assign each vertex a concrete suffix by traversing the graph's own arcs.
    # Code uses base 7 digits 1..6, first step in the highest digit.
    n=len(arcs)
    words=np.full(n,-1,np.int64)
    words[0]=0
    cnt=0
    total=0
    ndiff=0
    tight=0
    least=10**18
    worst=0
    maxlen=0
    a=np.zeros(16,np.int64)
    b=np.zeros(16,np.int64)
    xyz=np.zeros(3,np.int64)
    for i in range(n):
        v=words[i]
        assert v>=0
        m=0
        x=v
        while x>0:
            m+=1
            x//=7
        assert m<=15
        maxlen=max(m,maxlen)
        for k in range(m,0,-1):
            a[k]=v%7-1
            v//=7
        if i>0: assert a[1]==0
        allowed=0
        for d in range(6):
            a[0]=d
            xyz[:]=0
            blocked=False
            stop=0
            # Distances from the new tip, including the candidate step itself.
            for k in range(m+1):
                for j in range(3):
                    xyz[j]+=coords[a[k],j]
                norm=abs(xyz[0])+abs(xyz[1])+abs(xyz[2])
                if norm==0: blocked=True
                if k+1+norm<=16: stop=k+1
            e=arcs[i,d]
            assert blocked==(e==-1)
            if blocked: continue
            allowed+=1<<d
            cnt+=1
            # Canonical form by lexicographically minimizing over 48 isometries.
            # The eight maps fixing the first symbol at 0 suffice.
            best=7**16
            for t in range(8):
                mapped=0
                for j in range(stop):
                    mapped=7*mapped+1+U[d,t,a[j]]
                best=min(best,mapped)
            w=e//5
            if words[w]<0: words[w]=best
            assert words[w]==best
            # Classify the shape by collinearity and vector dot products.
            kind=4
            if m>=2:
                st=(a[2]//2==a[1]//2)+(d//2==a[1]//2)
                dp=0
                for j in range(3): dp-=coords[d,j]*coords[a[2],j]
                if st==2: kind=0
                elif st==1: kind=1
                elif dp==1: kind=2
                elif dp==0: kind=3
                else: kind=4
            assert e%5==kind
        # Independent unpruned pass, including sheets the main shortcut skips.
        bound=threshold*W[i]
        largest=0
        full=0
        for mask in range(1,64):
            if (mask & allowed)!=mask or (i==0 and mask!=63): continue
            total+=1
            s=0
            for d in range(6):
                if (mask>>d)&1:
                    e=arcs[i,d]
                    s+=W[e//5]*WGT[mask,d,e%5]
            if allowed==mask: full=s
            largest=max(largest,s)
        assert largest<=bound
        if largest>full: ndiff+=1
        if bound-largest<least:
            least=bound-largest
            tight=i
        worst=max(worst,(largest+W[i]-1)//W[i])
    return cnt,total,ndiff,tight,least,worst,maxlen

if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions')
    set_num_threads(min(3,get_num_threads()))
    st=monotonic()
    q=json.loads((base/'witness.json').read_text())
    WGT=reweight(q)
    assert np.array_equal(WGT,direct.weights(q))
    print('All exponential ceilings agree, highest',WGT.max(),flush=True)
    E,n=transfer.build(16,13000000,25)
    assert (len(E),n)==(12994574,53221763)
    print('Graph regenerated',round(monotonic()-st,2),flush=True)
    v=np.full(len(E),10**8,dtype=np.int64)
    for _ in range(35):
        assert v.min()>0 and v.max()<=10**9
        v=(direct.evaluate(E,v,WGT,int(WGT.max()))+4686200000-1)//4686200000+1
    assert v.min()>0 and v.max()<=10**9
    print('Integer candidate regenerated',v.min(),v.max(),round(monotonic()-st,2),flush=True)
    a=np.array([iso[iso[:,x]==0] for x in range(6)])
    out=inspect_every_arc(E,a,v,np.array(axes),4685277000)
    print('arcs, nonempty masks, proper subset wins, smallest slack index, smallest slack, worst ceil rate, longest suffix',out)
    print('PASS independent all-arc, all-mask verification',round(monotonic()-st,2))
