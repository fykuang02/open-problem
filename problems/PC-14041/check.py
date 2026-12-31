def neighbors(state,m):
    w,i,h = state
    n = len(w)
    def sw(j):
        u = list(w)
        u[i],u[j] = u[j],u[i]
        return tuple(u)
    if h == 'H':
        assert w[i]
        if i+1<n and w[i+1]==0:
            yield (sw(i+1),i+1,'H')
        else:
            yield (w,i,'L')
        if i and w[i-1]==0:
            yield (sw(i-1),i-1,'H')
        if i<m-1 and (not i or w[i-1]) and w[i+1]==0:
            yield (w,i+1,'L')
    else:
        if w[i] and (i==n-1 or w[i+1]):
            yield (w,i,'H')
        if i and not w[i-1]:
            yield (w,i-1,'L')
        if not w[i] and i+1<n:
            yield (w,i+1,'L')
        if i and i<m and not w[i] and w[i-1] and (i==1 or w[i-2]):
            yield (w,i-1,'H')

for m in range(4,26,2):
    start = (tuple([1]*m+[0]*m),m-1,'H')
    path = [start]
    while True:
        ns = list(neighbors(path[-1],m))
        if len(path)>1:
            ns.remove(path[-2])
        if not ns:
            break
        assert len(ns)==1 and len(path)<2*m*(m+1)
        path.append(ns[0])
    d = 2*m*(m+1)
    assert len(path)==len(set(path))==d
    assert path[-1]==(tuple([0]*m+[1]*m),0,'L')
    assert path[d//2-1][1:]==(m//2,'L')
    assert path[d//2][1:]==(m//2-1,'H')
    p = [j for j,(w,i,h) in enumerate(path) if 2*sum(w[:m])<m]
    assert min(p)>=d//2 and len(p)>=d//2-2*(m+1)
    print(m,d,len(p))
