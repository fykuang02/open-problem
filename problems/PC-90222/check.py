"""Exact arithmetic on the depth-two witness and the interface count."""
from fractions import Fraction as F
from itertools import product
def mm(a,b):
    return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def tr(x):return list(zip(*x))
def det(x):return x[0][0]*x[1][1]-x[0][1]*x[1][0]
for g in [F(1,10),F(1,2),F(59,100)]:
    C=[[F(1),g],[F(0),1-g]]
    S=mm(C,mm([[F(1,2),0],[0,F(1,2)]],tr(C)))
    for m in range(1,6):
        for B in product([0,1,2,3],repeat=m-1):
            X=S
            for v in B:
                H=[[C[0][i^j]**int(v!=0)*C[0][j]**int(v==3) for j in range(2)] for i in range(2)]
                X=mm(mm(X,H),S)
            d=det(mm(mm(C,X),tr(C)))
            assert d==(1-g)**2*det(S)**m*(1-g*g)**(m-1)*g**B.count(3)*int(0 not in B)
    print('gamma',g,'all depth-two tests through five sources passed')
q=F(3,5)
count=0
for labels in product(range(3),repeat=8):
    A=[i for i,c in enumerate(labels) if c==1]
    C=[i for i,c in enumerate(labels) if c==2]
    if not A or not C:continue
    dist=min(abs(i-j) for i in A for j in C)
    w=[x for x in labels if x]
    r=sum(i!=j for i,j in zip(w,w[1:]))
    assert r*dist<=7
    assert sum(q**(abs(i-j)-1) for i in A for j in C)<=r*q**(dist-1)/(1-q)**2
    count+=1
print('interface geometry checked on',count,'assignments')
for ell in range(1,80):
    size=ell+1+(ell+1)%2
    for n in range(size,250):
        st=list(range(1,n-size+2,size+4))
        assert len(st)*14*ell>=n
        a=[x+(size-1)*(i%2) for i,x in enumerate(st)]
        b=[x+(size-1)*(1-i%2) for i,x in enumerate(st)]
        assert min(abs(x-y) for x in a for y in b)>=ell
print('alternating endpoint packing checked through distance 79')
