def mul(a,b,p):
    cols = list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col))%p for col in cols] for row in a]
def power(a,s,p):
    b = [[int(i==j) for i in range(len(a))] for j in range(len(a))]
    while s:
        if s%2:
            b = mul(b,a,p)
        a = mul(a,a,p)
        s //= 2
    return b
def kernel(a,p):
    n = len(a)
    c = [[(a[i][j]-(i==j))%p for j in range(n)] for i in range(n)]
    rank = 0
    for j in range(n):
        pivot = next((i for i in range(rank,n) if c[i][j]),None)
        if pivot is None:
            continue
        c[rank],c[pivot] = c[pivot],c[rank]
        v = c[rank]
        inv = pow(v[j],-1,p)
        for i in range(rank+1,n):
            u = c[i]
            z = u[j]*inv
            c[i] = [(x-z*y)%p for x,y in zip(u,v)]
        rank += 1
    return n-rank
for p in [7,11,13,17,19]:
    n = p-1
    eye = [[int(i==j) for i in range(n)] for j in range(n)]
    k = [[6*(i==j)+2*((i-j)%n in [1,n-1]) for j in range(n)] for i in range(n)]
    a = [[x+2*y for x,y in zip(e,b)]+[2*x for x in e] for e,b in zip(eye,k)]
    a += [b+e for e,b in zip(eye,k)]
    r = p*(p*p-1)
    assert kernel(power(a,r,p),p)==2*n
    dims = [kernel(power(a,t,p),p) for t in range(1,5)]
    assert all(x<=4*t for t,x in enumerate(dims,1))
    assert power(a,2,10**9)[0][0]==213
    print("p",p,"N",n,"R",r,"kernel dimensions",dims)
