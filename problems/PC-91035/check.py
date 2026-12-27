from itertools import product
from math import sqrt
beta=sqrt(2)-(sqrt(3)+1)/2
K=74*sqrt(2)/beta
assert K/(sqrt(2)-1)<6000
for n,expected in ((2,4),(3,192)):
    V=range(n*n)
    d=lambda u,v:abs(u//n-v//n)+abs(u%n-v%n)
    choices=[[v for v in V if d(u,v)==1] for u in list(V)[1:]]
    count=0
    best=1.e8
    opt=[]
    for route in product(*choices):
        parent=(0,)+route
        paths=[]
        for u in V:
            path=[]
            while u not in path and u:
                path.append(u)
                u=parent[u]
            if u:break
            paths.append(path+[0])
        if len(paths)!=n*n:continue
        count+=1
        A=[sum(i in p for p in paths) for i in V]
        E=sum(sqrt(q) for q in A[1:])
        if E<best-1.e-10:
            opt=[]
            best=E
        if abs(E-best)<1.e-10:opt.append((paths,A))
    assert count==expected
    for paths,A in opt:
        for i,j in product(V,V):
            path=set(paths[i])^set(paths[j])
            for f in range(1,min((A[v] for v in path),default=0)+1):
                save=sum(sqrt(A[v])-(sqrt(A[v]+f)+sqrt(A[v]-f))/2 for v in path)
                assert save<=d(i,j)*sqrt(f)+1.e-11
    print("side",n,"trees",count,"optimal",len(opt),"two-way shortcut tests passed")
