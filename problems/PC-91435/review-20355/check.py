from fractions import Fraction as F
from collections import defaultdict

def mirror(a):
    hits=defaultdict(list)
    for i,x in enumerate(a):
        for k in range(1,2*x,2):
            hits[F(k,x)].append(i)
    W=[F(0)]*3
    V=W[:]
    prev=0
    word=[]
    gaps=[]
    for t,group in sorted(hits.items()):
        W=[w+(t-prev)*v for w,v in zip(W,V)]
        group.sort(key=lambda i:-W[i]/a[i])
        if len(group)==2:
            gaps.append(a[1]*W[0]-a[0]*W[1])
        for j in group:
            for i,x in enumerate(a):
                if i==j:
                    continue
                z=x*t
                s=z-2*((z+1)//2)
                if i in group and group.index(i)>group.index(j):
                    s=1
                V[i]-=a[j]*s
        word.extend(group)
        prev=t
    W=[w+(2-prev)*v for w,v in zip(W,V)]
    return word==word[::-1],gaps,W,V

pal,gaps,W,V=mirror([12,20,49])
assert pal and gaps==[-106,-116,116,106]
assert W==[8,F(40,3),-F(82,3)] and V==[0]*3
assert 20*W[0]==12*W[1]
print('palindrome',pal,'projections',*gaps,'W',*W,'V',*V)

from math import atan2, gcd, lcm, pi, sqrt

def integer_test(a):
    # Integer ticks compute exactly the same rational impulses as mirror.
    L=lcm(*a)
    hits=defaultdict(list)
    for i,x in enumerate(a):
        for k in range(1,2*x,2):
            hits[k*(L//x)].append(i)
    W=[0]*3  # L*W
    V=[0]*3
    prev=0
    gaps=[]
    word=[]
    for t,group in sorted(hits.items()):
        for i in range(3):
            W[i]+=(t-prev)*V[i]
        if len(group)==2:
            assert group==[0,1]
            gap=a[1]*W[0]-a[0]*W[1]
            gaps.append(F(gap,L))
            if gap<0:
                group.reverse()
        for j in group:
            for i,x in enumerate(a):
                if i==j:
                    continue
                b=a[j]
                h=t//(L//b)
                saw=(x*h+b)%(2*b)-b
                if saw==-b and group[0]==j:
                    assert i in group
                    saw=b
                V[i]-=saw
        word.extend(group)
        prev=t
    W=[F(w+(2*L-prev)*v,L) for w,v in zip(W,V)]
    return (word==word[::-1],gaps,W,V),word

def rotation_check(a,eps):
    # Independent event-driven integration. The reference word is read only
    # after the physical collision list has been obtained.
    D=sqrt(sum(x*x for x in a))
    d=[x/D for x in a]
    C=[0.,0.,0.,1.]
    S=d+[0.]
    co,si=(1-eps**2)/(1+eps**2),2*eps/(1+eps**2)
    labels=[]
    count=[0]*3
    theta=0.
    while True:
        roots=sorted((atan2(eps*C[3]-C[i],S[i]-eps*S[3])%(2*pi),i)
                     for i in range(3))
        t,j=roots[0]
        if t>=pi:
            break
        assert t>theta and roots[1][0]-t>1e-13
        theta=t
        labels.append(j)
        count[j]+=1
        for v in C,S:
            v[j],v[3]=co*v[j]-si*v[3],si*v[j]+co*v[3]
    assert -C[3]>0.99
    residual=max(abs(2*count[j]+C[j]/(eps*C[3])-d[j]*pi/eps)
                 for j in range(3))
    word=integer_test(a)[1]
    assert len(labels)>=2*len(word)
    assert all(j==word[i%len(word)] for i,j in enumerate(labels))
    print(a,'eps',eps,'complete words + trailing letters',
          *divmod(len(labels),len(word)), 'max |E_i|/eps %.3g'%(residual/eps))

def neutral(i,j):
    # j times the neutral first-period sum. Combine k and 2*j-k.
    total=0
    for k in range(1,j,2):
        u=(i*k+j)%(2*j)-j
        if u!=-j:
            total+=2*(j-k)*u
    return total

def sparse(bound):
    T=[[neutral(i,j) for j in range(bound+1)] for i in range(bound+1)]
    prim=0
    checked=0
    result=[]
    for x in range(2,bound+1,2):
        for y in range(x+2,bound+1,2):
            g=gcd(x,y)
            if (x//g)%2==0 or (y//g)%2==0:
                continue
            v=x*x+y*y
            h=T[y][x]-T[x][y]
            for z in range(1,bound+1,2):
                if gcd(g,z)!=1:
                    continue
                prim+=1
                num=-g*(z*h+x*T[y][z]-y*T[x][z])
                H,rem=divmod(num,z*v)
                if rem or 2*abs(H)>g*g or (H-g)%4:
                    continue
                checked+=1
                (pal,gaps,W,V),_=integer_test((x,y,z))
                assert len(gaps)==g
                hword=sum((2*g-2*i-1)*(1 if gap>=0 else -1)
                          for i,gap in enumerate(gaps))
                assert g*z*(y*W[0]-x*W[1])==-num+z*v*hword
                if pal and all(gaps) and y*W[0]==x*W[1]:
                    assert len(gaps)==g and V==[0]*3
                    assert sum((2*g-2*i-1)*(1 if gap>0 else -1)
                               for i,gap in enumerate(gaps))==H
                    result.append((x,y,z))
    return prim,checked,result

prim,checked,triples=sparse(376)
assert (prim,checked)==(1041316,1910)
assert triples==[(12,20,49),(12,20,169),(24,40,261)]
print('screened',prim,'exact word tests',checked,'passes',len(triples))
for a in triples:
    result,word=integer_test(a)
    assert mirror(a)==result
    print(a,'length',len(word),'projections',*result[1],'W',*result[2])
    for eps in (.001,.0005,.00025):
        rotation_check(a,eps)
