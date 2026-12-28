"""Exact finite checks of the subdivision argument."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod


def ways(q,t,x,y):
    a = (q-1)**t+(-1)**t*(q*(x==y)-1)
    assert a%q==0
    return a//q


def check_paths():
    comparisons = 0
    for q in range(4,9):
        for t in range(2,6):
            count = Counter()
            for xs in product(range(q),repeat=t+1):
                if all(x!=y for x,y in zip(xs,xs[1:])):
                    count[xs[0],xs[-1]] += 1
            for x,y in product(range(q),repeat=2):
                assert count[x,y]==ways(q,t,x,y)
                comparisons += 1
            assert max(count.values())*(q-2)<=min(count.values())*(q-1)
    print('path counts checked',comparisons)


C=range(4)
hubs=list(permutations(C))
pairs=list(combinations(C,2))


def check_influence():
    worst = F()
    cases=0
    for ts in product((2,3),repeat=4):
        for rest in product(C,repeat=3):
            weights=[]
            for y in C:
                weights.append([prod(ways(4,t,i,j) for i,j,t in zip(x,(y,)+rest,ts))
                                for x in hubs])
            for a,b in combinations(weights,2):
                x,y=sum(a),sum(b)
                tv=F(sum(abs(aa*y-bb*x) for aa,bb in zip(a,b)),2*x*y)
                worst=max(worst,tv)
                cases+=1
    assert worst<=F(1,5)
    print('conditional TV cases',cases,'max',worst,'bound',F(1,5))


def check_theta():
    # Four paths of length three from hub 0 to hub 1, both saturated.
    inner = {(x,y):set(product(*(set(C)-{a,b} for a,b in zip(x,y))))
             for x,y in product(hubs,repeat=2)}
    assert all(len(inner[x,y])==prod(ways(4,2,i,j) for i,j in zip(x,y))
               for x,y in inner)
    def tau(x,p):
        return tuple(p[0]+p[1]-i if i in p else i for i in x)
    def clear(x,z,p):
        return all(j not in p for i,j in zip(x,z) if i in p)
    law_checks=0
    minimum=F(1)
    for (x,y),zs in inner.items():
        for p in pairs:
            other=inner[tau(x,p),y]
            filtered={z for z in zs if clear(x,z,p)}
            assert filtered=={z for z in other if clear(tau(x,p),z,p)}
            assert len(zs)*4<=9*len(other)
            minimum=min(minimum,F(len(filtered),len(zs)))
            law_checks+=1
    assert minimum>=F(1,4)
    print('clean conditional laws by hub symmetry',law_checks,'min probability',minimum)
    edges = [(0,2+i) for i in C]+[(1,6+i) for i in C]+[(2+i,6+i) for i in C]
    adj=[{j for j,e in enumerate(edges) if j!=i and set(e)&set(f)}
         for i,f in enumerate(edges)]

    def check_component(col,p,ids):
        assert ids
        assert all(col[i] in p for i in ids)
        assert all(ids-{i}<=adj[i] for i in ids)
        assert all(col[j] not in p for i in ids for j in adj[i]-ids)

    all_states=sum(map(len,inner.values()))
    x,y=next(iter(inner))
    initial=(x,y,next(iter(inner[x,y])))
    seen={initial}
    todo=[initial]
    directed=0
    while todo:
        x,y,z=todo.pop()
        col=x+y+z
        nxt=[]
        for i in C:
            for color in set(C)-{x[i],y[i],z[i]}:
                check_component(col,(z[i],color),{8+i})
                nxt.append((x,y,z[:i]+(color,)+z[i+1:]))
        for j,h in enumerate((x,y)):
            for p in pairs:
                if clear(h,z,p):
                    check_component(col,p,{4*j+i for i in C if h[i] in p})
                    nxt.append((x,tau(y,p),z) if j else (tau(x,p),y,z))
        for a,b,c in nxt:
            assert c in inner[a,b]
            directed+=1
            if (a,b,c) not in seen:
                seen.add((a,b,c))
                todo.append((a,b,c))
    assert all_states==len(seen)
    print('q=Delta=4 theta coloring states reached',len(seen),'directed moves',directed)


if __name__=='__main__':
    check_paths()
    check_influence()
    check_theta()
