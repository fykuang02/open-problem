from collections import defaultdict
from itertools import product
def solve(width):
    # modulo 13 is safe as coordinates never leave [-5,5].
    W=width or 13
    def site(x,y):
        return (x%13)*W+(y%W)
    def add(i,j):
        return site(i//W+j//W,i%W+j%W)
    def neg(i):
        return site(-(i//W),-(i%W))
    sites=list(range(W*13))
    bits=[1<<i for i in sites]
    nn={i:[add(i,j) for j in [site(1,0),site(-1,0),site(0,1),site(0,-1)]] for i in sites}
    def mask(i,j):
        p=bits[i]+bits[j]
        return ((p,0,1),(0,p,1),(p,p,-1))
    def active(word):
        while word:
            a=word&-word
            yield a.bit_length()-1
            word-=a
    def sign(p):
        return 1-2*(p.bit_count()&1)
    def comm(A,t):
        out=defaultdict(int)
        for (r,x,z),v in A.items():
            if t=='T':
                for j in nn[r]:
                    # left multiplication, spectator travels to new final hole
                    out[j,x,z]-=v
                    for a,b,e in mask(r,j):
                        out[j,x^a,z^b]-=v*e*sign(b&x)
                for j in nn[0]:
                    # right multiplication, new initial hole at j
                    u=neg(j)
                    shift=lambda w:sum(bits[add(i,u)] for i in active(w))
                    X,Z=shift(x),shift(z)
                    R=add(r,u)
                    out[R,X,Z]+=v
                    for a,b,e in mask(0,u):
                        out[R,X^a,Z^b]+=v*e*sign(a&Z)
            else:
                edges=set()
                for i in active(x|z|1|bits[r]):
                    for j in nn[i]:
                        edges.add((min(i,j),max(i,j)))
                for edge in edges:
                    for a,b,e in mask(*edge):
                        delta=(0 if r in edge else sign(b&x))-(0 if 0 in edge else sign(a&z))
                        if delta:
                            out[r,x^a,z^b]+=v*e*delta
        return {k:v for k,v in out.items() if v}
    def dot(a,b):
        if len(a)>len(b): a,b=b,a
        s=sum(x*b.get(k,0) for k,x in a.items())
        assert s%2==0
        return s//2
    A={}
    for r,sgn in zip(nn[0][:2],(1,-1)):
        for a,b,e in ((0,0,1),)+mask(0,r):
            A[r,a,b]=sgn*e
    assert dot(A,A)==4
    ops={'':A}
    for l in range(1,5):
        for p in product('TJ',repeat=l):
            if l==4 and p[0]!='T':continue
            key=''.join(p)
            ops[key]=comm(ops[key[1:]],p[0])

    labels=[k for k in ops if len(k)%2==1]
    O=[(ops['T'+k],comm(ops[k],'J')) for k in labels]
    G=[[[sum(dot(X[t],Y[s]) for t in (0,1) for s in (0,1) if t+s==j) for j in range(3)] for X in O] for Y in O]
    v=[[dot(A,z) for z in X] for X in O]

    return G,v
from math import comb
from fractions import Fraction as F
def determinant(A):
    A=[row[:] for row in A]
    last=1
    for i in range(len(A)-1):
        u=A[i][i]
        assert u>0
        for j in range(i+1,len(A)):
            for k in range(i+1,len(A)):
                t=A[j][k]*u-A[j][i]*A[i][k]
                assert t%last==0
                A[j][k]=t//last
        last=u
    return A[-1][-1]
def coeffs(y):
    c=[F(0)]*11
    for i,v in enumerate(y):
        u=[F(v)]
        for j in range(11):
            if i==j:continue
            z=[F(0)]*(len(u)+1)
            for k,a in enumerate(u):
                z[k]-=j*j*a/(i*i-j*j)
                z[k+1]+=a/(i*i-j*j)
            u=z
        c=[a+b for a,b in zip(c,u)]
    assert all(x.denominator==1 for x in c)
    return list(map(int,c))
def positive(c,lo,hi):
    # Test (1+z)^10 p((lo+hi*z)/(1+z)), or p(lo+z) on final interval.
    q=[sum(a*comb(k,i)*lo**(k-i) for k,a in enumerate(c) if k>=i) for i in range(11)]
    if hi!=None:
        q=[sum(q[i]*(hi-lo)**i*comb(10-i,j-i) for i in range(j+1)) for j in range(11)]
    return min(q)>0
def check(w,G,v):
    D=[];A=[]
    for x in range(11):
        val=lambda p:sum(a*x**i for i,a in enumerate(p))
        M=[[val(p) for p in row] for row in G]
        V=[val(p) for p in v]
        assert M==list(map(list,zip(*M)))
        D.append(determinant(M))
        A.append(determinant([row+[z] for row,z in zip(M,V)]+[V+[4]]))
    d,a=coeffs(D),coeffs(A)
    assert min(d)>0
    P=lambda t:[4*t*u-1000*v for u,v in zip(d,a)]
    parity=[int(sum(s=='T' for s in lab)%2==0) for lab in ['T','J','TTT','TTJ','TJT','TJJ','JTT','JTJ','JJT','JJJ']]
    for i,p in enumerate(v):
        assert not p[1-parity[i]]
        for j,c in enumerate(G[i]):
            assert all(not z for k,z in enumerate(c) if (k+parity[i]+parity[j])%2)
    assert positive(P(633),F(0),F(1,4))
    assert all(positive(P(648),F(i,2),F(i+1,2)) for i in range(4))
    assert positive(P(648),F(2),None)
    print('width',w or 'plane','global < .648, J/t <= 1: < .633')
    for ratio in (F(0),F(1,2),F(1),F(2)):
        y=(ratio/2)**2
        f=lambda q:sum(z*y**j for j,z in enumerate(q))
        print('J/t',ratio,'upper envelope %.9f'%float(f(a)/(4*f(d))))

import sys
data=[[[[[2160,0,2112],[0,2016,0],[164736,0,95328],[0,142176,0],[0,163584,0],[55584,0,86976],[0,169728,0],[52896,0,126336],[95328,0,249216],[0,123456,0]],[[0,2016,0],[2208,0,4512],[0,108480,0],[168288,0,143616],[79488,0,67008],[0,248832,0],[62688,0,56448],[0,252288,0],[0,213312,0],[143616,0,535488]],[[164736,0,95328],[0,108480,0],[16469376,0,8238240],[0,10429584,0],[0,12719088,0],[5301312,0,4590144],[0,14549424,0],[4727664,0,6153216],[7435584,0,11136000],[0,7673280,0]],[[0,142176,0],[168288,0,143616],[0,10429584,0],[17499120,0,11726976],[8174064,0,6933888],[0,19015872,0],[6336192,0,6817536],[0,20458560,0],[0,16833792,0],[11616192,0,17339904]],[[0,163584,0],[79488,0,67008],[0,12719088,0],[8174064,0,6933888],[7533648,0,9026976],[0,10980576,0],[6489024,0,10125696],[0,13155072,0],[0,19139040,0],[5471232,0,7235328]],[[55584,0,86976],[0,248832,0],[5301312,0,4590144],[0,19015872,0],[0,10980576,0],[10848576,0,15442176],[0,9561216,0],[9425472,0,17030784],[6176448,0,15713280],[0,32575104,0]],[[0,169728,0],[62688,0,56448],[0,14549424,0],[6336192,0,6817536],[6489024,0,10125696],[0,9561216,0],[6372576,0,13768320],[0,11422656,0],[0,17573760,0],[4338240,0,5262336]],[[52896,0,126336],[0,252288,0],[4727664,0,6153216],[0,20458560,0],[0,13155072,0],[9425472,0,17030784],[0,11422656,0],[9296448,0,21346560],[6880608,0,24237696],[0,30417792,0]],[[95328,0,249216],[0,213312,0],[7435584,0,11136000],[0,16833792,0],[0,19139040,0],[6176448,0,15713280],[0,17573760,0],[6880608,0,24237696],[10259904,0,47494656],[0,20198784,0]],[[0,123456,0],[143616,0,535488],[0,7673280,0],[11616192,0,17339904],[5471232,0,7235328],[0,32575104,0],[4338240,0,5262336],[0,30417792,0],[0,20198784,0],[17906304,0,103084032]]],[[48,0],[0,72],[2160,0],[0,2208],[0,1056],[960,0],[0,960],[1056,0],[2112,0],[0,4512]]],[[[[2112,0,2112],[0,2016,0],[155520,0,93312],[0,138720,0],[0,159456,0],[53088,0,86592],[0,168288,0],[51168,0,126144],[93312,0,252288],[0,123264,0]],[[0,2016,0],[2208,0,4512],[0,104256,0],[163680,0,143232],[77472,0,66816],[0,247488,0],[61248,0,56448],[0,251328,0],[0,212736,0],[143232,0,540864]],[[155520,0,93312],[0,104256,0],[14951040,0,7946688],[0,9733152,0],[0,12062688,0],[4764000,0,4359552],[0,14044992,0],[4331712,0,5946240],[7014528,0,11043840],[0,7183872,0]],[[0,138720,0],[163680,0,143232],[0,9733152,0],[16379472,0,11327424],[7652832,0,6800064],[0,18136896,0],[5950464,0,6784512],[0,19616736,0],[0,16434624,0],[11095872,0,17544960]],[[0,159456,0],[77472,0,66816],[0,12062688,0],[7652832,0,6800064],[7025472,0,9061248],[0,10482048,0],[6134400,0,10328448],[0,12686592,0],[0,18896832,0],[5217408,0,7379328]],[[53088,0,86592],[0,247488,0],[4764000,0,4359552],[0,18136896,0],[0,10482048,0],[10419648,0,15557376],[0,9196416,0],[9010560,0,17151744],[5947776,0,15804672],[0,32812032,0]],[[0,168288,0],[61248,0,56448],[0,14044992,0],[5950464,0,6784512],[6134400,0,10328448],[0,9196416,0],[6119040,0,14153472],[0,11166336,0],[0,17702592,0],[4133760,0,5409792]],[[51168,0,126144],[0,251328,0],[4331712,0,5946240],[0,19616736,0],[0,12686592,0],[9010560,0,17151744],[0,11166336,0],[8884800,0,21545472],[6652032,0,24592128],[0,30675456,0]],[[93312,0,252288],[0,212736,0],[7014528,0,11043840],[0,16434624,0],[0,18896832,0],[5947776,0,15804672],[0,17702592,0],[6652032,0,24592128],[10112256,0,49184256],[0,20330496,0]],[[0,123264,0],[143232,0,540864],[0,7183872,0],[11095872,0,17544960],[5217408,0,7379328],[0,32812032,0],[4133760,0,5409792],[0,30675456,0],[0,20330496,0],[18023808,0,106386432]]],[[48,0],[0,72],[2112,0],[0,2208],[0,1056],[960,0],[0,960],[1056,0],[2112,0],[0,4512]]]]
for w,(G,v) in zip((4,0),data):
    if '--rebuild' in sys.argv:
        assert solve(w)==(G,v)
    check(w,G,v)
