"""Exact combinatorial, interpolation and exponent checks for slab.md & rotation.md."""
from fractions import Fraction as F
from itertools import product
from math import prod

def check(cond):
    if not cond:
        raise AssertionError("counterexample")

def forest():
    # Term types in (F) include a constant, a dropped external point or an arrow.
    # -1 denotes external, -2 constant.
    n, active, sharp = 0,0,0
    for k in range(1,7):
        V = range(k)
        choices = [(-1,-2)+tuple(c for c in V if c!=b) for b in V]
        for out in product(*choices):
            graph = {b:c for b,c in enumerate(out) if c>=0}
            l = out.count(-2)
            for v in V:
                walked = set()
                while v in graph:
                    if v in walked:
                        del graph[v]
                        break
                    walked.add(v)
                    v = graph[v]
            n += 1
            f = len(graph)
            check(2*f>=k-out.count(-1)-l)
            check(F(12,5)*l+f>=F(k-out.count(-1),2))
            sharp += (2*f==k and l==0)
            while graph:
                leaves = set(graph).difference(graph.values())
                check(len(leaves)>0)
                for v in leaves:
                    active += 1
                    del graph[v]
    print("functional graphs",n,"leaf removals",active,"fully active sharp cases",sharp)

def interpolation(t,p):
    def rule(c):
        pts = range(c-p,c+p+1)
        return {j:prod((t-i)/(j-i) for i in pts if i!=j) for j in pts}
    c = t.numerator//t.denominator
    if t==c+F(1,2):
        w,v = rule(c),rule(c+1)
        return {j:(w.get(j,0)+v.get(j,0))/2 for j in w.keys()|v.keys()}
    return rule(c+int(t-c>F(1,2)))

def linear_algebra():
    count = 0
    for p in range(1,8):
        for x in range(-27,28):
            t = F(x,6)
            w = interpolation(t,p)
            check(w=={-j:q for j,q in interpolation(-t,p).items()})
            check(sum(map(abs,w.values()))<=1+2*sum(F(1,j) for j in range(1,p+1)))
            for j in range(2*p+1):
                check(sum(a*k**j for k,a in w.items())==t**j)
                count += 1
    print("longitudinal and transverse polynomial reproductions",count)

def reverse_split():
    # Each integer stands for a distinct field/offset/weight tuple.
    n = 0
    for m in range(2,26):
        q = 2*(m-1)
        steps = tuple((j+1)**2*(-1)**j for j in range(q))
        times = tuple((j+1)**3+9 for j in range(q))
        pos = tuple(sum(steps[:2*i]) for i in range(m))
        slabs = (None,)+tuple(min(times[2*i-1:2*i+1]) for i in range(1,m-1))+(None,)
        for s in range(1,m):
            b = 2*s-1
            pivot = sum(steps[:b])
            for side in (0,1):
                if side==0:
                    a,t,inds = steps[:b], times[:b], tuple(range(s))
                else:
                    a = tuple(-j for j in steps[b:][::-1])
                    t,inds = times[b:][::-1], tuple(range(m-1,s-1,-1))
                reflected = a+tuple(-j for j in a[::-1])
                T = t+t[::-1]
                slots = inds+inds[::-1]
                middle = sum(a)
                for h,i in enumerate(slots):
                    check(sum(reflected[:2*h])-middle==pos[i]-pivot)
                    if h!=0 and h+1<len(slots):
                        check(slabs[i]==min(T[2*h-1:2*h+1]))
                    n += 1
    print("split positions and adjacent slab sizes",n)

def powers():
    check(F(12,5)-F(1,2)==F(19,10))
    check(F(1,8)-F(22,256)>F(1,32))
    check(F(1,3)*F(1,2)>F(1,8))
    check(F(1,2)-F(2,256)==F(63,128))
    check(F(1,40)*4+F(39,10)==4)
    check(F(8,2*10**7)<F(1,2*10**6))
    check(F(24,5)-4==F(4,19)*(F(24,5)-1))
    for n in range(2,1001):
        N = 100*(n+1)
        last = 2*((n+1)//2)
        check(F(38*N,10*(N-last+2))<=F(39,10))
        check(F(6*N,24*N)==F(1,4))
        ell = F(1,2*10**7*n**4)
        d = F(1,10**19*N*n**8)
        check(ell**2/(16*24*N)>d and 4*d<1)
        u = d/(n+1)
        check(d-u*n==u)
    print("growth recursion and angle exponents: n = 2..1000")

if __name__=="__main__":
    forest()
    linear_algebra()
    reverse_split()
    powers()
