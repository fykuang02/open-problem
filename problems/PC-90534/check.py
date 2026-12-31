from itertools import product

def check(L):
    V = list(product(range(L),range(L),range(L),range(2)))
    E = {v:set() for v in V}
    for v in V:
        if v[-1]: continue
        for j in range(4):
            w = tuple((a-(k==j))%L for k,a in enumerate(v[:3]))+(1,)
            E[v].add(w)
            E[w].add(v)
    X,T,Y = set(V),set(),set()
    peak=0
    for i in V:
        X.remove(i)
        T.add(i)
        assert not E[i]&Y
        peak=max(peak,len({v[0] for v in T}))
        assert len(T)<=8*L*L
        for u in sorted((E[i]|{i})&T):
            if not E[u]&X:
                T.remove(u)
                Y.add(u)
                assert not E[u]&X
    assert len(Y)==len(V) and peak<=4
    print("L",L,"changes",2*len(V),"max active slices",peak)
for L in (3,4,7,11,16):
    check(L)
