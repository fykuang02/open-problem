"""Integer certificate for the ten-bond weighted spectral diameter."""
from itertools import combinations

def certify():
    # S^z_tot = +1/2 contains a vector of every spin multiplet on eleven sites.
    configs=[sum(1<<j for j in subset) for subset in combinations(range(11),5)]
    index={w:i for i,w in enumerate(configs)}
    weights=[(j*(11-j))**2 for j in range(1,11)]
    graph=[[(index[w^(3<<j)],a) for j,a in enumerate(weights)
            if ((w>>j)^(w>>(j+1)))&1] for w in configs]
    # Twice the weighted singlet sum, conjugated by the alternating sign.
    def action(v):
        return [sum(a*(v[i]+v[j]) for j,a in row) for i,row in enumerate(graph)]
    v=[1]*len(configs)
    for _ in range(99):
        v=action(v)
    u=action(v)
    assert len(configs)==462 and min(v)>0
    total=sum(weights)
    assert all(10*y<14*total*x for x,y in zip(v,u))
    bound=max((10**8*y+2*total*x-1)//(2*total*x) for x,y in zip(v,u))
    print("sites 11, central sector",len(v),"sum of weights",total)
    print("weighted diameter / sum of weights <=",bound,"/ 100000000 < 7/10")
    print("all component inequalities strict at integer power 99")

if __name__=="__main__":
    certify()
