"""Independent finite checks of the C1 draft. Run with or without -OO.

Usage: python -I -B -OO check_referee.py [PC646_DIR BAI_CERTIFICATE_JSON]
No large certified-rectangle replay. The small rectangles compare two helper
implementations to exact state enumeration. The torus is rebuilt in a
different period basis and evaluated with independent exponential bounds.
"""
from collections import Counter
from fractions import Fraction as R
from itertools import combinations, product
from math import prod
from pathlib import Path
import sys
from types import SimpleNamespace

here=Path(__file__).resolve()
if len(sys.argv)==1:
    draft=here.parent
    cert=here.parent/'certificate.json'
elif len(sys.argv)==3:
    draft=Path(sys.argv[1]).resolve()
    cert=Path(sys.argv[2]).resolve()
else:
    raise SystemExit(__doc__)
sys.path.insert(0,str(draft))
import numpy as np
import verify as V
import integer_boxes as I

def test(ok,*where):
    if not ok:
        raise ArithmeticError(where)

def spin(mask,x):
    return (-1)**((mask&x).bit_count())

def mean(f,o):
    return R(sum(w*spin(o,i) for i,w in enumerate(f)),sum(f))

def replicas():
    pairs=[(1<<i)+(1<<j) for i,j in combinations(range(4),2)]
    a=[16+4*sum(spin(m,s) for m in pairs)+spin(15,s) for s in range(16)]
    b=[17+spin(15,s) for s in range(16)]
    c=[2+spin(15,s) for s in range(16)]
    def F(t,m,v):
        return sum(spin(m,s)*a[s]*v[s^t] for s in range(16))
    test(min(a)>0)
    counts=Counter()
    for t,m in product(range(16), repeat=2):
        if spin(m,t)>0 or m.bit_count()%2:
            continue
        counts[m.bit_count()]+=1
        test(F(t,m,b)>0,t,m)
        test(F(t,m,c)>0 if m!=15 else F(t,m,c)<0,t,m)
    for f,g in [(a,R(1,4)),(c,R(3,8))]:
        test(mean([w*(4+3*spin(12,i)) for i,w in enumerate(f)],3)==g)
    # Six spins. Test all exterior subsets in this list, all 64 observables.
    ex=[(17,3,1),(34,2,1),(12,4,3),(39,7,4),(16,9,1),(56,5,2)]
    total=0
    for enable in range(1<<len(ex)):
        E=[prod(u+v*spin(m,s) for j,(m,u,v) in enumerate(ex)
                if enable>>j&1) for s in range(64)]
        G,H=([f[s%16]*w for s,w in enumerate(E)] for f in (a,b))
        for m in range(64):
            test(mean(G,m)>=mean(H,m),enable,m)
            total+=1
    # Negative control for the exterior-ferromagnet assumption.
    G=[(2+spin(3,s))*(2-spin(6,s)) for s in range(8)]
    H=[2*(2-spin(6,s)) for s in range(8)]
    test(mean(G,5)==-R(1,4)<mean(H,5)==0)
    print('replicas',sorted(counts.items()),total,
          'moments, pair-only and antiferromagnetic controls passed')

# Independent power series for exp(-x). Alternate up to two consecutive
# orders for 0<=x/64<=1, then use only monotone squaring.
def enclosure(x,bits):
    test(0<=x<=64)
    unit=1<<bits
    y=R(x)/64
    val=z=R(1)
    for j in range(1,42):
        val+= (term := -z*y/j)
        z=term
    lo=int(val*unit)
    hi=int((val-z*y/42)*unit)+1
    for _ in range(6):
        lo=lo*lo//unit
        hi=(hi*hi+unit-1)//unit
    return lo,hi

def exponential():
    for x in [R(0),R(1,128),R(1,2),R(1),R(119,2),R(64)]:
        lo,hi=enclosure(x,180)
        k=V.small_exp(x.numerator,x.denominator)
        test(k<<60<=lo<=hi<=(k+2)<<60,x)
    test(V.small_exp(120,1)==0)
    print('independent exponential interval tests passed')

def rectangles():
    # One bit means down here. Exactly 4 incidences per down spin, subtract
    # two per internal down-down edge. All other uncounted neighbours plus.
    cases=[(1,2,0,1),(2,3,0,5),(3,3,1,7),(3,3,3,6),(3,3,0,8)]
    checked=0
    for W,L,A,B in cases:
        N=W*L
        box=SimpleNamespace(W=W,L=L,X=(A%W,A//W),Y=(B%W,B//W))
        split=(box.X[1]+box.Y[1]+1)//2
        mask=[m for m in range(1<<N) if not (m&(1<<A|1<<B))]
        mask=mask[::-1]+mask[::13]  # duplicates and asymmetric sorting
        E=[(i,j) for i,j in combinations(range(N),2)
           if abs(i%W-j%W)+abs(i//W-j//W)==1]
        basic=[4*s.bit_count()-2*sum((s>>i)&(s>>j)&1 for i,j in E)
               for s in range(1<<N)]
        def hist(m):
            return Counter(d+2*(s&~m).bit_count() for s,d in enumerate(basic))
        polys=[tuple(hist(m|a<<A|b<<B) for a,b in [(1,1),(0,0),(0,1),(1,0)])
               for m in mask]
        rows=np.array([[m>>j*W&((1<<W)-1) for j in range(L)] for m in mask],
                      dtype=np.int64)
        ix=V.halves(box,rows,split)
        beta=R(43627,100000)
        lo,hi=enclosure(2*beta,160)
        for kind,q,bits in [('dyadic',3,3),('down',lo,160),('up',hi,160)]:
            k=6*N
            P=[q**j<<(bits*(k-j)) for j in range(k+1)]
            exact=[]
            for ps in polys:
                a,b,c,d=[sum(r*P[j] for j,r in p.items()) for p in ps]
                exact.append((a*b,c*d))
            if kind=='dyadic':
                calc=V.partition(box,ix,q/(1<<bits))
                for row,values in enumerate(exact):
                    for i,z in enumerate(values):
                        test(abs(R(float(calc[i][row]))*(1<<(2*k*bits))-z)
                             <=R(z,1<<44),'binary64',W,L,row,i)
                        checked+=1
            else:
                arr=I.pair_products(box,ix,beta,kind=='up')
                for row,values in enumerate(exact):
                    for i,z in enumerate(values):
                        delta=(z<<(4*I.BITS))-(arr[i,row]<<(2*k*bits))
                        test(0<=delta if kind=='down' else delta<=0,kind,W,L,row,i)
                        test(abs(delta)<z<<(4*I.BITS-60),'integer slack')
                        checked+=1
    print('rectangles',checked,'checks, both directed enclosures and binary64')

def translated_shapes(shapes):
    # Generate the point group by rotation and reflection, enumerate absolute
    # bounding-box locations rather than matching a vertex to each anchor.
    for row in shapes:
        P=list(map(tuple,row['pts']))
        forms=set()
        for _ in range(4):
            P=[(-y,x) for x,y in P]
            for h in [1,-1]:
                X=min(x for x,y in P)
                Y=min(h*y for x,y in P)
                forms.add(frozenset((x-X,h*y-Y) for x,y in P))
        for form in forms:
            for i,j in product(range(-6,4),repeat=2):
                yield frozenset((x+i,y+j) for x,y in form),row['c_int']

def shape_checks(block):
    loc={(x,y) for x,y in product(range(-3,4),repeat=2) if abs(x)+abs(y)<=3}
    B=sorted(x for x in loc if abs(x[0])+abs(x[1])==3)
    order=B+sorted(loc-set(B))
    test(order==V.vertices)
    def bits(q):
        return sum(1<<order.index(s) for s in q)
    sides=[{(s*i,t*(3-i)) for i in range(4)} for s,t in product([-1,1],repeat=2)]
    terms=Counter()
    costs={name:Counter() for name in block['pairs']}
    for q,w in translated_shapes(block['shapes']):
        I=loc&q
        if len(I)>=2:
            terms[bits(I)]+=w<<(16+len(I)-len(q))
            for f in sides:
                T=q&f
                if len(T)>=2:
                    terms[bits(T)]-=w<<(15+len(T)-len(q))
        if (0,0) in q:
            for name,cost in costs.items():
                v=tuple(map(int,name[1:]))
                if v in q:
                    residual=q-{(0,0),v}
                    cost[residual]+=w if residual else 2*w
    test(dict(V.integer_terms(block['shapes']))=={m:u for m,u in terms.items() if u})
    for name,raw in block['pairs'].items():
        box=V.Rectangle(name,raw,block['shapes'])
        shifted=[(x-box.X[0],y-box.X[1]) for x,y in raw['sites']]
        c=Counter({frozenset():box.C})
        for t,w in box.terms:
            c[frozenset(x for j,x in enumerate(shifted) if t>>j&1)]+=w
        test(c==costs[name],name)
    # Several full spin words and their complements, including sign masks.
    sample=[0,1,4,5,6,7,19,1633,4071,4095]
    A=V.energy(V.integer_terms(block['shapes']),np.array(sample,dtype=np.int64))
    for i,base in enumerate(sample):
        for inner in [0,1,7,257,1009,4095,6146,8191]:
            word=base+(inner<<12)
            total=sum(w for m,w in terms.items() if m&word in (0,m))
            test(int(A[i,inner])==total,'subset transform',base,inner)
    print('patch',sum(1 for u in terms.values() if u),'unanimity terms',
          len(costs),'displacements,',8*len(sample),'energy samples')
    independent_patch(terms,order)

def independent_patch(terms,order):
    # Use 81 boundary supports directly and dense exact integer matrix
    # multiplication instead of the interior zeta transform.
    C=[z for z in order[:12]]
    perms=[]
    for sign in (-1,1):
        X=[(x,sign*y) for x,y in C]
        for _ in range(4):
            X=[(-y,x) for x,y in X]
            perms.append([C.index(z) for z in X])
    def canonical(j):
        return min(min(v,4095-v) for v in
                   (sum(1<<p[k] for k in range(12) if (j>>k)&1) for p in perms))
    cls=[canonical(j) for j in range(4096)]
    reps=sorted(set(cls))
    test(len(reps)==298 and list(V.ref)==reps)
    test(all(reps[k]==s for s,k in zip(cls,V.cls)))
    bwords=np.array(reps,dtype=np.int64)
    iwords=np.arange(8192,dtype=np.int64)
    outer=sorted(set(m%4096 for m in terms))
    T=np.zeros((len(outer),8192),np.int64)
    for m,w in terms.items():
        T[outer.index(m%4096),(iwords&(m>>12))==m>>12]+=w
    Y=((bwords[:,None]&outer)==outer).astype(np.int64)@T
    Y+=((bwords[:,None]&outer)==0).astype(np.int64)@T[:,::-1].copy()
    test(np.abs(Y).max()<1<<48)
    # Unordered edges, classified only by the squared radial distances.
    K=(44001964,44003844,43978335,44260155,44212754,43966805)
    classes=[(4,9),(2,5),(4,5),(1,4),(1,2),(0,1)]
    J=np.zeros_like(Y)
    d=np.zeros_like(Y)
    bits=[bwords[:,None]>>j&1 for j in range(12)]
    bits+=[iwords[None,:]>>j&1 for j in range(13)]
    for i,j in combinations(range(25),2):
        x,y=order[i]
        r,s=order[j]
        if abs(x-r)+abs(y-s)==1:
            tag=classes.index(tuple(sorted((x*x+y*y,r*r+s*s))))
            mismatches=bits[i]^bits[j]
            J+=K[tag]*(1-2*mismatches)
            d+=mismatches
    test(np.abs(J).max()<20*10**8)
    # Products of 6-bit digit factors. Use the same fixed shifts, but a
    # joint rational energy and a different Taylor bound for every digit.
    scale=1<<120
    def sums(den,word):
        digits=((36*den).bit_length()+5)//6
        table={}
        worst=0
        for j in range(digits):
            for i in range(64):
                x=R(i<<(6*j),den)
                if x>36:
                    continue
                l,h=enclosure(x,120)
                table[j,i]=l
                worst=max(worst,h-l)
        err=(worst+1)*digits*8192
        def weight(z):
            test(0<=z<=36*den)
            prod=scale
            j=0
            while z:
                prod=(prod*table[j,z&63])>>120
                j+=1
                z>>=6
            return prod
        return [sum(weight(z) for z in line) for line in word],err
    beta=R(136337,312500)
    den=(1<<48)*5**7
    test(den%beta.denominator==0)
    coef=2*int(beta*den)
    def lines():
        for row,mis in zip(Y,d):
            yield (n*coef+((1<<48)-e)*5**7 for e,n in zip(row.tolist(),mis.tolist()))
    W,eW=sums(den,lines())
    H,eH=sums(10**8,(row.tolist() for row in 20*10**8-J))
    w=np.array([W[reps.index(j)] for j in cls],dtype=object)
    h=np.array([H[reps.index(j)] for j in cls],dtype=object)
    error=4096*(eW*max(H)+eH*max(W)+eW*eH)
    even=np.array([j for j in range(4096) if j.bit_count()%2==0])
    ix=np.arange(4096)
    bad=0
    worst=None
    for t in reps:
        y=w*h[t^ix]
        for j in reversed(range(12)):
            view=y.reshape(-1,2,1<<j)
            a,b=view[:,0].copy(),view[:,1].copy()
            view[:,0]=a+b
            view[:,1]=a-b
        odd=np.array([(int(j)&t).bit_count()%2 for j in even],dtype=bool)
        bad+=int(np.count_nonzero(y[even[~odd]]<=error))
        if t:
            m,s=min((y[j],int(j)) for j in even[odd])
            test(m>error,t,m)
            ratio=(R(m-error,y[0]+error),t,s)
            worst=ratio if worst is None else min(worst,ratio)
    a,b,c,d=(4,5,6,7)
    test((w[a]+eW)*(w[d]+eW)*(h[b]+eH)*(h[c]+eH)<w[b]*w[c]*h[a]*h[d])
    val,t,s=worst
    test(val>R(90902,10**16) and (t,s)==(1633,4071))
    print('full patch 304128 signs, worst flip and support',t,s,
          'normalized x1e21 lower floor',int(val*10**21),
          'complementary even tests below error',bad)

def torus():
    # Representatives 0<=x<6, 0<=y<3 of the period lattice generated by
    # (6,0), (3,3). Centre the diamonds at the origin. Classify the orbit
    # by the two squared radial distances about the unique containing centre.
    K=(44001964,44003844,43978335,44260155,44212754,43966805)
    test(V.K==K and V.DEN==10**8 and V.BETA==R(136337,312500))
    classes=[(4,9),(2,5),(4,5),(1,4),(1,2),(0,1)]
    sites=list(product(range(6),range(3)))
    centers=[(3*i,3*j) for i in range(-2,5) for j in range(-2,4)
             if (i+j)%2==0]
    bonds=[]
    for i,(x,y) in enumerate(sites):
        for h,k in [(1,0),(0,1)]:
            a=x+h
            b=y+k
            choices=[(r,s) for r,s in centers if abs(x-r)+abs(y-s)<=3
                     and abs(a-r)+abs(b-s)<=3]
            (r,s),=choices
            tag=classes.index(tuple(sorted(((x-r)**2+(y-s)**2,(a-r)**2+(b-s)**2))))
            D,b0=divmod(b,3)
            C,a0=divmod(a-3*D,6)
            j=sites.index((a0,b0))
            bonds.append((i,j,C,D,tag))
    sizes=[sum(t==j for _,_,_,_,t in bonds) for j in range(6)]
    test(sizes==[4,8,8,4,8,4])
    test(len({tuple(sorted((i,j))) for i,j,_,_,_ in bonds})==36)
    hist=[]
    old=V.twist_counts()
    for n,(u,v) in enumerate(product(range(2),repeat=2)):
        # Holonomy on (6,0) is u+v, on (3,3) is u. Pin spin zero.
        words=np.arange(1<<17,dtype=np.int32)<<1
        val=np.zeros((len(words),6),dtype=np.int8)
        for i,j,C,D,tag in bonds:
            val[:,tag]+=np.where(((words>>i)^(words>>j)^((u+v)*C+u*D))&1,-1,1).astype(np.int8)
        def classes_count(arr):
            return Counter(np.ascontiguousarray(arr).view('V6').reshape(-1).tolist())
        test(classes_count(val)==classes_count(old[n]),'twist',u,v)
        hist.append(classes_count(val))
    # Distinct shift sum(J_e), no byte tables, positive exact product.
    def ratio(k):
        ex=[{w:enclosure(R((s-w)*z,10**8),120) for w in range(-s,s+1,2)}
            for s,z in zip(sizes,k)]
        bounds=[]
        for h in hist:
            total=[0,0]
            for label,count in h.items():
                t=[x if x<128 else x-256 for x in label]
                for j in (0,1):
                    total[j]+=count*prod(e[w][j] for e,w in zip(ex,t))
            bounds.append(total)
        (lo,hi),*rest=bounds
        # Normalize 1 - sum(twisted)/untwisted, retaining interval order.
        return (1-R(sum(y for _,y in rest),lo),1-R(sum(x for x,_ in rest),hi))
    lo,hi=ratio(K)
    floor=lambda x:x.numerator//x.denominator
    m=floor(lo*10**21)
    test(m==floor(hi*10**21) and lo>R(14033866,10**14),m)
    neg=ratio([43000000]*6)
    test(neg[1]<0)
    print('torus histogram matches all four twists, normalized x1e21 floor',m,
          'uniform 0.43 control negative')

if __name__=='__main__':
    replicas()
    exponential()
    rectangles()
    shape_checks(V.read_data(cert))
    torus()
