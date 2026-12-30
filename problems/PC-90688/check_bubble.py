"""Exact finite tests for bubble.md. No input file or fitted numbers.
Run python -I -B check_bubble.py, optionally inserting -OO before the filename.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def need(condition):
    if not condition:
        raise ArithmeticError("finite identity failed")


def join(edges, mask, set_):
    while True:
        old = set_
        for j, e in enumerate(edges):
            if mask >> j & 1 and e & set_:
                set_ |= e
        if old == set_:
            return set_


def order_index(mask):
    return mask & -mask


def path(edges, mask, start, target):
    seen = {start: 0}
    todo = [start]
    for x in todo:
        if x == target:
            return seen[x]
        for j, e in enumerate(edges):
            if mask >> j & 1 and e & x and e ^ x not in seen:
                seen[e ^ x] = seen[x] | (1 << j)
                todo.append(e ^ x)
    raise ArithmeticError("missing connection")


def parity(edges, mask):
    out = 0
    for j, e in enumerate(edges):
        if mask >> j & 1:
            out ^= e
    return out


def inject(edges, left, plane, x, y, marks):
    # Bits in x and y give the labelled colours X and Y. All other
    # labelled edges have colour Z, toggled when Y changes off X.
    reach = {u: join(edges, x|y, u) & plane for u in marks}
    p = order_index(reach[marks[0]] | reach[marks[1]])
    if not p:
        return None
    u, v = marks if reach[marks[0]] & p else marks[::-1]
    step = path(edges, x|y, u, p)
    x, y = x ^ step, y ^ step
    need(parity(edges, x) == u ^ p and parity(edges, y) & left == v)
    blocked = join(edges, x|y, plane & (p-1))
    need(not (blocked & (u | v | p)))
    free = sum(1 << j for j,e in enumerate(edges) if not x>>j & 1 and not blocked&e)
    # Deterministic affine translation chosen from v and the free edges.
    can = join(edges, free, v) & plane
    need(can != 0)
    y ^= path(edges, free, v, order_index(can))
    need(parity(edges, y) & left == 0)
    need(order_index(join(edges, x|y, u) & plane) == p)
    step = path(edges, x|y, u, p)
    x, y = x ^ step, y ^ step
    need(parity(edges, x) == 0 and parity(edges, y) & left == u and not x & y)
    return u, x, y


def colour():
    vertices = [1, 2, 4, 8, 16]
    possible = [u | v for u,v in combinations(vertices, 2) if u < 8]
    total = hits = active = 0
    graphs = [tuple(possible[i] for i in range(9) if m>>i & 1) for m in range(512)]
    graphs += [(3,3,3,9,10,17,18), (3,5,6,9,9,10,12,17,18,20)]
    for edges in graphs:
        images = set()
        for colors in product((0,1,2), repeat=len(edges)):
            x = sum(1<<i for i,c in enumerate(colors) if c == 1)
            if parity(edges,x):
                continue
            y = sum(1<<i for i,c in enumerate(colors) if c == 2)
            odd = parity(edges,y) & 7
            if odd.bit_count() != 2:
                continue
            marks = [k for k in vertices if k&odd]
            if join(edges, x|y, marks[0]) & 24:
                hits += 1
            out = inject(edges,7,24,x,y,marks)
            if out is not None:
                key = (odd,out)
                need(key not in images)
                images.add(key)
                active += 1
            total += 1
    need(hits == active and hits > 0)
    print("coloured multigraphs",len(graphs),"eligible",total,"distinct hit images",active)


class Currents:
    # A log coupling K has exp(K)=q. The scaled current weights of
    # absent, positive even and odd multiplicities are 2q,(q-1)^2,q^2-1.
    def __init__(self, n, edges):
        self.n, self.edges = n,edges
        self.full = (1<<n)-1
        self.cache = {}
        self.comp_cache = {}

    def z(self,A,B=0):
        need(not B & ~A)
        if A not in self.cache:
            raw = {0:1}
            for u,v,q in self.edges:
                if (u|v)&A != u|v:
                    continue
                cur = {}
                for m,t in raw.items():
                    for d,w in [(0,F(q*q+1,2*q)),(u|v,F(q*q-1,2*q))]:
                        cur[m^d] = cur.get(m^d,0) + t*w
                raw=cur
            self.cache[A]=raw
        return self.cache[A].get(B,0)

    def g(self,A,B):
        return self.z(A,B)/self.z(A)

    def component(self,A,o,a):
        # Invert the disjoint component expansion, independently
        # of the labelled colouring argument.
        key=(A,o,a)
        if key in self.comp_cache:
            return self.comp_cache[key]
        ans=self.z(A,o^a)*self.z(A)
        P=A
        while P:
            P=(P-1)&A
            if P&o and P&a:
                ans-=self.component(P,o,a)*self.z(A^P)**2
        need(ans>=0)
        self.comp_cache[key]=ans
        return ans

    def mass(self,o,a,allowed):
        D=self.full
        return sum(self.component(C,o,a)*self.z(D^C)**2 for C in range(D+1)
                   if C&o and C&a and C&~allowed == 0)/self.z(D)**2

    def exact_spins(self):
        n=self.n
        w=[]
        for m in range(1<<n):
            w.append(prod(F(q) if ((u|v)&m).bit_count()!=1 else F(1,q)
                          for u,v,q in self.edges))
        for B in range(1<<n):
            need(sum(z*(-1)**((B&m).bit_count()) for m,z in enumerate(w)) ==
                 (1<<n)*self.z(self.full,B))

    def test_contacts(self):
        D=self.full
        cnt=0
        failures=0
        vertices=[1<<i for i in range(self.n)]
        for o,a,y in product(vertices,repeat=3):
            if len({o,a,y})<3:
                continue
            g=self.g
            for keep in range(D+1):
                if not keep&o or not keep&a or keep&y:
                    continue
                lhs=self.mass(o,a,keep)
                if lhs==0:continue
                for U in range(D+1):
                    if not U&o or not U&y or U&a:
                        continue
                    rhs=0
                    for i,j,_ in self.edges:
                        for u,v in [(i,j),(j,i)]:
                            if u&U and v&U and u&keep:
                                cov=g(D,u^v^a^y)-g(D,u^v)*g(D,a^y)
                                need(cov>=0)
                                rhs+=g(D,o^u)*g(D,o^v)*cov
                    if g(U,o^y)>0:
                        need(lhs*g(U,o^y)<=rhs)
                        cnt+=1
                        failures+=lhs*g(D,o^y)>rhs
        return cnt,failures


def tests():
    counts=[]
    for es in [
        [(1,2,2),(2,4,3),(4,8,2),(8,16,4),(16,1,2),(2,8,4)],
        [(1,2,9),(2,4,7),(4,8,8),(1,16,2),(16,8,2)],
        [(1,2,2),(1,4,2),(2,4,3),(2,8,3),(4,16,2),(1,8,2),(8,16,4)]]:
        D=Currents(5,es)
        D.exact_spins()
        counts.append(D.test_contacts())
    need(sum(s for _,s in counts)>0)
    print("restricted AG tests",sum(c for c,_ in counts),
          "wrong-domain rejections",sum(s for _,s in counts))

    checks=0
    for a,b,c,d in product((2,3),repeat=4):
        # Two interior vertices on either side and two plane sites.
        es=[(1,2,a),(1,4,b),(2,8,c),(1,8,d),(16,32,a),
            (16,4,b),(32,8,c),(16,8,d),(4,8,3)]
        D=Currents(6,es)
        g=D.g
        D.exact_spins()
        for u,v in [(1,2),(2,1)]:
            full=g(63,u^v)
            hit=full-D.mass(u,v,3)
            need(hit<=2*(g(63,u^(v<<4))+g(63,v^(u<<4))))
            need(g(3,u^v)>=full-g(63,u^(v<<4)))
            checks+=1
    print("plane and half-space",checks)


def gram():
    # Nonisotropic free 3x3 test with a local symmetric energy.
    points=list(product(range(-1,2),repeat=2))
    edges=[(1<<i,1<<j,2 if x[0]==y[0] else 3)
           for i,x in enumerate(points) for j,y in enumerate(points)
           if i<j and sum(abs(a-b) for a,b in zip(x,y))==1]
    D=Currents(9,edges)
    D.exact_spins()
    g=lambda m:D.g(511,m)
    o=1<<points.index((0,0))
    terms=[u|v for u,v,_ in edges if (u|v)&o]
    def dist(a,b):
        return sum(g(t^a^b)-g(t)*g(a^b) for t in terms)/(g(o^a)*g(o^b))
    M=range(9)
    G=[[dist(1<<i,1<<j) for j in M] for i in M]
    need(all(G[i][i]==0 and min(G[i])>=0 for i in M))
    # Exact Schur tests of every anchored kernel.
    for k in M:
        H=[[G[i][k]+G[j][k]-G[i][j] for i in M] for j in M]
        for i in M:
            need(H[i][i]>=0)
            if not H[i][i]:
                need(not any(H[i][i:]))
                continue
            for j,l in product(range(i+1,9),repeat=2):
                H[j][l]-=H[j][i]*H[i][l]/H[i][i]
    print("anchored Gram matrices",len(M))


def geometry():
    count=0
    for r,A in [(2,3),(3,4),(4,5)]:
        D=A+2
        norm=lambda p:max(map(abs,p))
        minus=lambda p,q:tuple(x-y for x,y in zip(p,q))
        def tip(p):
            k=next(i for i,v in enumerate(p) if abs(v)==norm(p))
            return tuple((D*r if p[k]>0 else -D*r) if j==k else 0
                         for j in range(3))
        def hop(x,y):
            need(norm(minus(x,y))>=r)
            need(any(a*b>0 and min(abs(a),abs(b))>=2*r for a,b in zip(x,y)))
        tips=set()
        for p in product(range(-A*r,A*r+1),repeat=3):
            if norm(p)<2*r:continue
            t=tip(p)
            hop(p,t)
            tips.add(t)
            count+=1
        for x,z in combinations(tips,2):
            d=[x,z]
            if all(a+b==0 for a,b in zip(x,z)):
                d.insert(1,next(p for p in tips if p!=x and p!=z))
            for p,q in zip(d,d[1:]):
                w=tuple(a+b for a,b in zip(p,q))
                hop(p,w)
                hop(q,w)
                need(norm(w)==D*r)
    need(F(23,4500)-F(1,1800)>F(1,220))
    print("shell-to-tip hops",count)


if __name__=="__main__":
    colour()
    tests()
    gram()
    geometry()
