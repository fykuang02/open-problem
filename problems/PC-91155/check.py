"""Exact weighted check of one- and two-contact routes for circumference four."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product

# At each vertex half-edges 0,1,2,3 mean W,E,N,S.
# Codes pair 0 to code+1, and pair the remaining two.
pairings = ((1,0,3,2), (2,3,0,1), (3,2,1,0))
weights = (2,1,1)  # p = 1/2


def pairing(a,b):
    return (a ^ b) - 1


def test(L, a, b):
    n = 4*L
    ports = set(range(4)) - {a,b}
    wire = {u:next(iter(ports-{u})) for u in ports}

    def components(config):
        # Each returned walk is (start half-edge, ordered visits, end half-edge).
        seen = set()
        paths = []
        for root in [(a,0),(b,0)]+[(n-4+j,1) for j in range(4)]+list(product(range(n),range(4))):
            if root in seen:
                continue
            x,h = root
            path = []
            while True:
                assert (x,h) not in seen
                t = pairings[config[x]][h]
                seen.update(((x,h),(x,t)))
                path.append((x,h,t))
                if t==0 and x<4 and x not in wire or t==1 and x>=n-4:
                    end = (x,t)
                    break
                wired=t==0 and x<4
                if t == 0:
                    x = wire[x] if x<4 else x-4
                elif t == 1:
                    x += 4
                else:
                    x = x//4*4 + (x+(1 if t==2 else -1))%4
                h=0 if wired else t^1
                if (x,h)==root:
                    end=None
                    break
            paths.append((root,path,end))
        assert len(seen)==4*n
        return paths

    table = {c:components(c) for c in product(range(3),repeat=n)}
    mass = {c:2**c.count(0) for c in table}
    death = sum(mass[c] for c,P in table.items() if P[0][2]==(b,0))
    bound = [F(0),F(0),F(0)]
    images = defaultdict(set)
    budget = Counter()
    for c,paths in table.items():
        if paths[0][2]==(b,0):
            continue
        left = {x:h for x,h,_ in paths[0][1]}
        right = {x:h for x,h,_ in paths[1][1]}

        def use(edits):
            z=list(c)
            for x,h,t in edits:
                z[x]=pairing(h,t)
                assert z[x]!=c[x]
            z=tuple(z)
            assert table[z][0][2]==(b,0)
            visits = [x for x,_,_ in table[z][0][1]]
            counts=Counter(visits)
            ok=[x for x in visits if counts[x]==1]
            assert all(x in ok for x,_,_ in edits)
            assert [x for x in ok if x in {v[0] for v in edits}]==[v[0] for v in edits]
            key=tuple((x,c[x]) for x,_,_ in edits)
            assert key not in images[z]
            images[z].add(key)
            k=len(edits)
            num=F(1)
            den=F(1)
            for x,_,_ in edits:
                num*=F(weights[z[x]],4-weights[z[x]])
                den*=F(weights[c[x]],4-weights[z[x]])
            r=len(ok)
            choose=r if k==1 else r*(r-1)//2
            assert mass[c]*num==mass[z]*den
            bound[k]+=mass[c]*num/choose
            budget[z,k]+=den/choose

        for x in left.keys() & right.keys():
            use([(x,left[x],right[x])])
        for _,walk,end in paths[2:]:
            for i,(x,h,t) in enumerate(walk):
                if x not in left:
                    continue
                for j,(y,g,u) in enumerate(walk):
                    if y not in right:
                        continue
                    assert i!=j
                    if i<j or end is None:
                        use([(x,left[x],t),(y,g,right[y])])
                    if i>j or end is None:
                        use([(x,left[x],h),(y,u,right[y])])
    assert max(budget.values())<=1
    assert all(0<z<=death for z in bound[1:])
    direct=F(0)
    for c,paths in table.items():
        if paths[0][2]!=(b,0):
            continue
        once={x for x,m in Counter(x for x,_,_ in paths[0][1]).items() if m==1}
        rr={x for _,arc,end in paths[1:] if end is not None for x,_,_ in arc}
        fraction=F(len(once & rr),len(once)) if once else F(0)
        assert budget[c,1]==fraction
        direct+=mass[c]*fraction
    assert direct==bound[1]
    total=4**n
    print(f"L={L} free={a},{b} environments={len(table)} "
          f"death={F(death,total)} direct={bound[1]/total} via_one={bound[2]/total}")


if __name__=="__main__":
    for L in (1,2):
        for b in (1,2):
            test(L,0,b)
