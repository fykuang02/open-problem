"""One-sided integer certificate. Python 3.10+, no nonstandard packages."""
from itertools import permutations
D = 10**12
directions = (1, 1j, -1, -1j)
orders = list(permutations((0, 1, 3)))
roots = [(0,)+p for p in permutations((1, 2, 3))]
def tree(depth, root, relative=None, tail=False):
    # Identifier 0 is the truncation, 1 is an earlier trap.
    shapes = [None, ()]
    ids = {():1}
    blocked = set()
    if tail:
        for i in range(1,depth+2):
            blocked.add(-i)
            if relative:
                blocked.update(-i+directions[j] for j in relative[:relative.index(0)])
    seq = [tuple((h+a)%4 for a in relative) if relative else root for h in range(4)]
    def visit(site, incoming, left):
        if left == 0:
            return 0
        blocked.add(site)
        new = []
        children = []
        for j in root if incoming is None else seq[incoming]:
            y = site+directions[j]
            if y not in blocked:
                children.append(visit(y,j,left-1))
                new.append(y)
                blocked.add(y)
        for y in new:
            blocked.remove(y)
        blocked.remove(site)
        key = tuple(sorted(children))
        if key not in ids:
            ids[key] = len(shapes)
            shapes.append(key)
        return ids[key]
    idx = visit(0,0 if tail else None,depth)
    return shapes,idx

def lower(g,p,x):
    out=[x]
    for children in g[0][1:]:
        a=p
        for j in children:
            if out[j]>=D:
                a=D
                break
            a=min(D,(a*D)//(D-out[j]))
        out.append(a)
    return out[g[1]]

def bound(g,p,cap):
    x=p
    for j in range(1,cap+1):
        y=lower(g,p,x)
        if y>=D:
            return j
        if y==x:
            return 0
        x=y
    return 0

def test(L,p):
    # Root reflection pairs, relabeling turns under reflection.
    cases = [(r,o) for r in roots if r.index(1)<r.index(3)
             for o in [None]+orders]
    worst=[]
    for k in range(1,L+1):
        t=[bound(tree(k,r,o),p,3000) for r,o in cases]
        worst.append(max(t) if all(t) else -t.count(0))
    a=min(lower(tree(L,r,o),p,p) for r,o in cases)
    last=[lower(tree(L,roots[0],o,True),p,a) for o in orders]
    last.extend(lower(tree(L,r,None,True),p,a) for r in roots if r.index(1)<r.index(3))
    print("depth",L,"threshold",p,"scale",D)
    print("max iterations for depths 1 through L",worst)
    print("minimum prefix",a,"suffixes",last)
    assert min(worst)>0 and min(last)==D
if __name__=='__main__':
    test(12,11425*D//100000)
