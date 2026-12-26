from itertools import product
from functools import lru_cache
from math import sqrt
import numpy as np

def moves(w,edges,q):
    for i,k in edges:
        if (w[i]-w[k])%q in (1,q-1):
            z=list(w)
            z[i],z[k]=z[k],z[i]
            yield tuple(z), (i,k)

def binary(vertices,edges):
    words=list(product(range(2),repeat=len(vertices)))
    lookup={w:i for i,w in enumerate(words)}
    links=[(vertices.index(i),vertices.index(j)) for i,j in edges if i in vertices and j in vertices]
    mat=np.zeros((len(words),)*2)
    for i,w in enumerate(words):
        for z,_ in moves(w,links,2):
            mat[i,lookup[z]]=1
    return mat

for deg in range(1,5):
    val=np.linalg.eigvalsh(binary(list(range(deg+1)),[(0,i+1) for i in range(deg)]))[-1]
    assert abs(val-[0,1,sqrt(2),2,sqrt(6)][deg])<1.e-12
    assert val/2<=sqrt(6)/2-(4-deg)*(sqrt(6)/2-1)+1.e-12
    print('star',deg,'norm',round(val,8))
x=7/12
d=np.sqrt(np.array([1-x,x,x,1-x])/2)
a=np.kron(d,d)
density=d@binary([0,1],[(0,1)])@d/2+1.5*(a@binary([0,1,2,3],[(1,2)])@a)
assert abs(density-49/48)<1.e-13
print('dimer product',round(density,9))

edges=[(0,1),(0,2),(1,3),(2,3)]
def connected(parts):
    groups=[{i} for i in range(4)]
    for i,j in parts:
        left=next(g for g in groups if i in g)
        right=next(g for g in groups if j in g)
        if left!=right:
            groups.remove(right)
            left.update(right)
    return tuple(sorted(tuple(sorted(g)) for g in groups))

@lru_cache(None)
def energy(group):
    return np.linalg.eigvalsh(binary(list(group),edges))[-1]
parts={connected([e for e,f in zip(edges,flags) if f]) for flags in product(range(2),repeat=4)}
assert len(parts)==12
for q in (5,7,8):
    unseen=set(product(range(q),repeat=4))
    records=[]
    while unseen:
        w=min(unseen)
        unseen.remove(w)
        sector=[w]
        marked=set()
        for v in sector:
            for z,link in moves(v,edges,q):
                marked.add(link)
                if z in unseen:
                    unseen.remove(z)
                    sector.append(z)
        groups=connected(marked)
        assert groups in parts
        for group in groups:
            labels={w[i] for i in group}
            assert any(labels<={(a+j)%q for j in range(len(group))} for a in labels)
        op=np.zeros((len(sector),)*2)
        for i,v in enumerate(sector):
            for z,_ in moves(v,edges,q):
                op[i,sector.index(z)]=1
        spectrum=np.linalg.eigvalsh(op)
        assert spectrum[-1]<=sum(energy(g) for g in groups)+1.e-12
        records.extend(spectrum)
    assert len(records)==q**4
    for s in (.5,1.,1.5):
        score=max((len(part)+s*sum(energy(g) for g in part))/4 for part in parts)
        measured=np.log(np.sum(q**(s*np.array(records))))/(4*np.log(q))
        assert score-np.log(q/(q//2))/np.log(q)<=measured+1.e-12
        assert measured<=score+(2*np.log(2)+np.log(4))/np.log(q)
        print('q',q,'s',s,'F2',round(score,7),'scaled finite pressure',round(measured,7))

# Integer certificates for the three local spectral inequalities in the appendix.
# The final inequalities use exact integers. The iterates are witnesses.
from scipy.sparse import coo_matrix
# The vector construction can use rounding. The spectral tests are integral.
def adjacency(n,links,fields=()):
    x=np.arange(1<<n,dtype=np.int64)
    rows=[];cols=[];data=[]
    for i,j,c in links:
        subset=x[((x>>i)^(x>>j))%2==1]
        rows.append(subset)
        cols.append(subset^(1<<i)^(1<<j))
        data.append(np.full(len(subset),c,dtype=np.int64))
    for i,c in fields:
        rows.append(x)
        cols.append(x^(1<<i))
        data.append(np.full(len(x),c,dtype=np.int64))
    return coo_matrix((np.concatenate(data),(np.concatenate(rows),np.concatenate(cols))),
                      shape=(len(x),)*2).tocsr()

# Row sums stay below 100. Start and normalize at 10^10 to avoid overflow.
scale=10**10
def trial(A,div,rounds):
    v=np.full(A.shape[0],scale,dtype=np.int64)
    assert np.max(A@np.ones_like(v))<100 and np.min(A.data)>=0
    for _ in range(rounds):
        z=A@v+12*v
        # Check the component bound 10^15 after each iteration.
        v=z//div+1
        assert np.max(v)<10**15
    return v

# Star pairs with adjacent centers. Matrix is twice the sum of half-stars.
for a in range(1,5):
    for b in range(1,a+1):
        links=[(0,1,2)]+[(0,i,1) for i in range(2,a+1)]+[(1,i,1) for i in range(a+1,a+b)]
        M=adjacency(a+b,links)
        # a rational upper bound for the half-star cost available per vertex,
        # including the credit for pair gains.
        z=[0,500000,707107,1000000,1224745]
        saving=[0,0,0,60000,36500]
        cap=z[a]+z[b]-saving[a]-saving[b]
        def testcap(M,cap):
            # Normalize independently in each particle number block.
            x=np.arange(M.shape[0],dtype=np.int64)
            nums=np.bitwise_count(x)
            v=np.full(len(x),scale,dtype=np.int64)
            for _ in range(300):
                z=M@v+4*v
                maxima=np.zeros(16,dtype=np.int64)
                np.maximum.at(maxima,nums,z)
                # Rounding is immaterial, as we check the final positive vector exactly.
                v=np.maximum(1,(scale*z.astype(float)/maxima[nums]).astype(np.int64))
            assert np.min(v)>0 and np.max(v)<=scale
            return np.all((M@v)*500000<=v*cap)
        assert testcap(M,cap),(a,b)
print('ten adjacent-star bounds certified')

# Six-rung ladder. Sum of weights on each leg and on the rungs is 12.
R=[1,3,4,3,1]; T=[0,2,4,4,2,0]
A=adjacency(12,[(6*k+i,6*k+i+1,c) for k in range(2) for i,c in enumerate(R)]
              +[(i,i+6,c) for i,c in enumerate(T)])
# A strictly positive resolvent witness, using the geometric series below cap.
def upper(A):
    v=np.full(A.shape[0],scale,dtype=np.int64)
    for _ in range(4000):
        z=A@v+5*v
        v=z*125//(24*111+5*125)+scale
        assert np.max(v)<10**14
        if np.all((A@v)*125<=24*111*v):return np.min(v)>0
    return False
assert upper(A)
print('ladder upper bound 111/125')

# Reflected tiles, three by five. Test a Rayleigh quotient of twice
# the free square hopping with a boundary field for every missing neighbor.
links=[]
fields=[]
for i in range(15):
    r,c=divmod(i,5)
    if c<4:links.append((i,i+1,2))
    if r<2:links.append((i,i+5,2))
    if c in (0,4):fields.append((i,1))
    if r in (0,2):fields.append((i,1))
A=adjacency(15,links,fields)
v=trial(A,52,80)
num=sum(int(a)*int(b) for a,b in zip(v,A@v))
den=sum(int(a)*int(a) for a in v)
assert 500*(num-8*den)>2*15*533*den
print('plane per-site lower witness',round((num/den-8)/30,8))
for s in range(2,36):
    per=2*next(t for t in range(1,100) if t*t>=4*s)
    assert 11883*s-2290*per <10660*(s-1),(s,per)
print('small cluster perimeter comparison through size 35')
