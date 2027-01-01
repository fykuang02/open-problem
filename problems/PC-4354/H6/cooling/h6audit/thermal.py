from field import *
def sign(orb,a):
    return -1 if (a%(1<<orb)).bit_count()%2 else 1
def subsite(k):
    sites=[x for x in range(3) if (k>>x)&1]
    for a,b in ((0,1),(1,-1),(1,1),(2,-1),(2,1),(0,-1)):
        remap={x:a+b*(x-sites[0]) for x in sites}
        if min(remap.values())>=0 and max(remap.values())<=2:yield remap
def line_terms(d):
    terms=defaultdict(int)
    for word,val in d.items():
        mask=sum(1<<k for k in set(o//2 for a,o in word))
        maps=list(subsite(mask))
        if len(maps)==6:maps=maps[::2]
        demand(12%len(maps)==0)
        for m in maps:
            w=tuple((a,2*m[o//2]+o%2) for a,o in word)
            terms[w]+=val*(12//len(maps))
    return terms
def matrix(d):
    A=[[0]*64 for _ in range(64)]
    for word,val in d.items():
        if val:
            for i,y,v in transition(word):
                A[i][y]+=v*val
                A[y][i]+=v*val
    return A
def lift(cell):
    d=derivative(cell,return_terms=True)
    a=matrix(line_terms(d[L]))
    c=matrix(d[C])
    b=max(row[i]+sum(abs(v) for j,v in enumerate(row) if i!=j) for i,row in enumerate(c))
    return a,F(b,2**69)
def thermal(mu,T,n,test=F(0),y=F(1)):
    # one-site mean and directed bond mean
    A=[[0]*64 for _ in range(64)]
    for i,row in enumerate(A):
        for x in range(3):
            if (i>>(2*x))&3==3:row[i]+=n*(mu-16-2*(1+test+y)*T)/3
        row[i]+=n*i.bit_count()*T*y/3
        for b in (0,1):
            for s in (0,1):
                a=2*b+s;v=a+2
                if i&(1<<a)==0 or i&(1<<v):continue
                j=i^(1<<a)^(1<<v)
                w=sign(a,i)*sign(v,j)
                A[i][j]+=w*n*(((i>>(a^1))&1)+((i>>(v^1))&1))
                A[j][i]=A[i][j]
    return A
