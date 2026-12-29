"""Independent exact regressions. Run with Python -I -B in this directory."""
import itertools as it
import sys
import runpy
from functools import lru_cache
from math import prod
from pathlib import Path

source = Path(__file__).resolve().parent
def check(v):
    if not v:
        raise ArithmeticError('failed exact check')

def pair(x,y):
    return (1<<x) ^ (1<<y)

def high_temp(n, edges):
    # For each edge, 2 * (k if equal else 1) = (k+1)+(k-1) s_i s_j.
    w = [1] + [0] * ((1<<n)-1)
    for a,b,k in edges:
        m = pair(a,b)
        w = [(k+1)*v + (k-1)*w[x^m] for x,v in enumerate(w)]
    return [x*(1<<n)//(1<<len(edges)) for x in w]

def mixed(moments,x,y,terms):
    a = pair(x,y)
    return sum(c*(moments[0]*moments[pair(i,j)^a] -
                  moments[a]*moments[pair(i,j)]) for i,j,c in terms)

def cube(rows):
    # Contract the high-temperature edge expansion along axis 0.
    # The supplied verifier uses spin layers along axis 2.
    ratios=(2,3,4)
    coeff=(5,7,2)
    pts,o,Z,g,r = rows((1,1,1),ratios,coeff)
    links = [(i,i+3,3) for i in range(6)] + [(i,i+1,4) for i in range(9) if i%3!=2]
    H = [1]+[0]*511
    for i,j,k in links:
        H = [(k+1)*value + (k-1)*H[x^pair(i,j)] for x,value in enumerate(H)]
    V = [3**(9-a.bit_count()) for a in range(512)]
    @lru_cache(None)
    def left(s):
        return [sum(H[a^s]*V[a]*H[b^a] for a in range(512)) for b in range(512)]
    @lru_cache(None)
    def moment(m):
        s,t,u = [m>>k & 511 for k in (0,9,18)]
        q=left(min(s,u))
        num = sum(q[b^t]*V[b]*H[b^max(s,u)] for b in range(512))
        check(num%(1<<27)==0)
        return num>>27
    check(moment(0)==Z)
    terms=[(pair(13,i),coeff[a]) for i,x in enumerate(pts) if sum(map(abs,x))==1
           for a in range(3) if x[a]]
    for i,j in it.product(range(27),repeat=2):
        n=pair(i,j)
        G=moment(n)
        R=sum(c*(Z*moment(n^d)-G*moment(d)) for d,c in terms)
        check((G,R)==(g[pts[i],pts[j]],r[pts[i],pts[j]]))
    print('High-temperature match for 3D cube',27**2)

def audit_routines():
    rows = runpy.run_path(str(source / 'check_mirrors.py'))['spin_rows']
    cube(rows)
    for n,ratios,coeff in ((1,(3,4),(5,6)),(2,(3,2),(1,0)),(2,(3,2),(0,1))):
        pts,o,Z,g,r = rows((n,1),ratios,coeff)
        e = []
        terms = []
        for i,(x,y) in enumerate(pts):
            for a,p in enumerate(((x+1,y),(x,y+1))):
                if p in pts:
                    e.append((i,pts.index(p),ratios[a]))
                    if p==o or (x,y)==o:
                        terms.append((i,pts.index(p),coeff[a]))
        t = high_temp(len(pts),e)
        check(Z==t[0])
        for i,j in it.product(range(len(pts)),repeat=2):
            key = pts[i],pts[j]
            check(g[key]==t[pair(i,j)] and r[key]==mixed(t,i,j,terms))
        print('High-temperature match for free lattice', n,ratios,coeff,len(pts)**2)
    routine = runpy.run_path(str(source / 'check_dense.py'))['spin_checks']
    captured = {}
    def profile(frame,event,arg):
        if frame.f_code == routine.__code__ and event == 'return':
            captured.update(frame.f_locals)
    sys.setprofile(profile)
    try:
        routine()
    finally:
        sys.setprofile(None)
    edges = [(i,i+6,4) for i in range(6)]
    edges += [(i,i+3,9) for i in (0,1,2,6,7,8)]
    edges += [(j+i,j+(i+1)%3,5) for i in range(3) for j in (0,3,6,9)]
    t = high_temp(12,edges)
    check(t[0] == captured['z'])
    for i,j in it.product(range(12),repeat=2):
        check(captured['spin'][i][j]==t[pair(i,j)])
        check(captured['q'][i][j]==mixed(t,i,j,[(0,1,1),(0,2,1)]))
    print('High-temperature match for periodic lattice', 144)

def fk():
    # Two fixed vertices 0,1 and reflected open halves {2,3},{4,5}.
    # All spin moments by FK parity in every cluster.
    cnt = wrong = strict = 0
    for a,b,c in it.product((2,4),(2,3,6),(1,5)):
        edges = [(0,1,a),(2,3,b),(4,5,b),(0,2,2),(0,4,2),
                 (1,3,4),(1,5,4),(2,4,c),(3,5,2)]
        t = [0]*64
        for bits in it.product((0,1),repeat=len(edges)):
            comp = list(range(6))
            w = 1
            for used,(i,j,k) in zip(bits,edges):
                if used:
                    w *= k-1
                    comp = [comp[i] if z==comp[j] else z for z in comp]
            if not w:
                continue
            masks = [sum(1<<i for i,r in enumerate(comp) if r==v) for v in set(comp)]
            for s in range(64):
                if all((s&m).bit_count()%2==0 for m in masks):
                    t[s]+=w<<len(masks)
        check(t==high_temp(6,edges))
        for u in ([(0,1,1)],[(0,2,1),(0,4,1)],[(2,4,1)],
                  [(0,1,3),(1,2,2),(1,4,2),(3,5,5)],[(0,2,1)]):
            mirror = [0,1,4,5,2,3]
            for x,y in it.product((2,3),range(4)):
                d = t[0]-t[pair(x,mirror[x])]
                gap = t[pair(x,y)]-t[pair(x,mirror[y])]
                lhs = (mixed(t,x,mirror[y],u)-mixed(t,x,y,u))*d
                rhs = mixed(t,x,mirror[x],u)*gap
                if u==[(0,2,1)]:
                    wrong += lhs<rhs
                else:
                    check(d>0 and lhs>=rhs>=0)
                    cnt+=1
                    strict += lhs>rhs
    check(strict and wrong)
    print('FK reflection',cnt,'strict',strict,'counterexamples for unpaired bond',wrong)

def geometry():
    # All 20 corner choices. Rational lengths x/137 at multiple dyadic scales.
    def cell(z):
        k = (1<<(z.bit_length()-1))//h
        return (z//k*k,z//k*k+k-1)
    cnt = 0
    for h in (2**17,2**19,2**23):
        for x in [137*(1<<e)+offset for e in (26,31,67,130) for offset in (-157,1,119)]:
            for j in range(20):
                r = 481+2*j
                u,v = cell(x*r//(40*137))
                check(12*x<=137*u and 137*v<=13*x)
                for y in (x*(5*r-4)//(200*137),-(-x*(5*r+4)//(200*137)),26*x//137,26*x//137+1):
                    for p,q in it.product((u,v),cell(y)):
                        check(100*137*abs(p-q)>=x and 3000*abs(p-q)>=max(p,q))
                        cnt+=1
    print('Absolute-coordinate endpoints',cnt)
    # Sum of all absolute Lagrange coefficients via integer cross multiplication.
    tests=0
    for n in (8,10,13):
        for k in range(1, n//2):
            for m in range(2*k+2,n+1):
                for subset in it.combinations(range(n),m):
                    step=m//(k+1)
                    a=subset[::step][:k+1]
                    d=[prod(abs(z-t) for t in a if t!=z) for z in a]
                    den=prod(d)
                    for x in range(n):
                        num=sum(prod(abs(x-t) for t in a if t!=z)*(den//d[j]) for j,z in enumerate(a))
                        check(m**k*num <= (22*n)**k*den)
                        tests+=1
    print('Lagrange absolute sums',tests)

if __name__=='__main__':
    audit_routines()
    fk()
    geometry()
