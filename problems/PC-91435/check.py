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
