"""Independent direct Fock actions for signs and Clifford contractions."""
import sys
from pathlib import Path
from itertools import combinations
from collections import defaultdict
sys.path.insert(0,str(Path(__file__).resolve().parent))
from costs import expand,average,act,check,xyz,read

def apply_m(state,k):
    # Majorana axis k: c+c^+ or -i(c-c^+).
    j=k//2
    parity=(state% (1<<j)).bit_count()
    if k&1:parity+=(state>>j)&1
    return state^(1<<j), (1j if k&1 else 1)*(-1)**parity
def fword(x,c,word):
    for j in reversed(word):
        x,z=apply_m(x,j)
        c*=z
    return x,c
def clifford_multiply(a,b):
    phase=(-1)**sum(i>j for i in a for j in b)
    return tuple(sorted(set(a)^set(b))),phase
def gram(d):
    o=defaultdict(int)
    for a,v in d.items():
        for b,w in d.items():
            k,z=clifford_multiply(a,b)
            o[k]+=(-1)**(len(a)*(len(a)-1)//2)*z*v*w
    return o
def split(d,r):
    e=defaultdict(dict)
    for u,c in d.items():
        for m in combinations(u,r):
            t=tuple(j for j in u if j not in m)
            a,z=clifford_multiply(m,t)
            check(u==a)
            e[m][t]=z*c
    return e
def odd():
    for n in (3,5):
        # Dense exact cubic, sparse quintic with intersections of every order.
        d={a:3-(7*i)%13 for i,a in enumerate(combinations(range(11),n)) if n==3 or i%3==0}
        r=gram(d)
        for k,x in ([(1,1)] if n==3 else [(1,1),(3,-2)]):
            for t in split(d,k).values():
                for a,v in gram(t).items():r[a]-=x*v
        r[()]-=(-2 if n==3 else 16)*sum(x*x for x in d.values())
        check(all(v==0 for v in r.values()))
        print('Clifford identity',n,'words',len(d))

def direct(u,c,expr):
    for a,s,x,y in reversed(expr):
        j=2*((x%3)*3+(y%3))+s
        if (u>>j)&1!=a:return 0,0
        c*=(-1)**((u%(1<<j)).bit_count())
        u^=1<<j
    return u,c

def hops(odd):
    out=[]
    for i in range(3):
        for j in range(3):
            for s in (0,1):
                for a in (-1,1):
                    out.append(([(0,s,i+a,j),(1,s,i,j)],a if odd else 1))
    return out

def test(words):
    # A direct average of translated words on the 3x3 torus. The test
    # words have x,y in a two-site range. All winding terms included.
    total=0
    for m,v in words:
        check(v==1)
        B=average([(m,v)])
        for odd in (True,False):
            X=act(B,odd)
            states=(0,1,3,20911,97314,2**18-1,0x15555,0x22222)
            direct_matrix=defaultdict(int)
            map_matrix=defaultdict(complex)
            for t,w in X.items():
                # coefficient of the form for each homogeneous grade
                phase=(1j if len(t)==4 else 1)*(1 if odd else 1j)
                for i in range(3):
                    for j in range(3):
                        g=tuple(4*((x+i)%3*3+(y+j)%3)+b for x,y,b in map(xyz,t))
                        for s in states:
                            u,c=fword(s,w*phase,g)
                            map_matrix[s,u]+=c
            # Unrelated Fock implementation. Sum skew-adjoint projected
            # monomials, then hop before and after. Factor 32 = 64/2.
            HH=hops(odd)
            for dx in (-1,1):
                for dy in (-1,1):
                    for rot in (0,1):
                        for flip in (0,1):
                            par=sum(1-2*a for a,s,x,y in m if s==1)
                            w=32*(-1)**(par*(flip+rot))
                            for i in range(3):
                                for j in range(3):
                                    b=[(a,s^flip,i+dx*(y if rot else x),j+dy*(x if rot else y)) for a,s,x,y in m]
                                    for h,q in HH:
                                        for t,z in [(b,w),([(1-a,s,x,y) for a,s,x,y in reversed(b)],-w)]:
                                            # H B-B H. Disjoint supports commute.
                                            if not {(s,x%3,y%3) for a,s,x,y in t}&{(s,x%3,y%3) for a,s,x,y in h}:continue
                                            for s in states:
                                                for op,k in [(h+t,1),(t+h,-1)]:
                                                    u,c=direct(s,k*q*z,op)
                                                    if c:direct_matrix[s,u]+=c
            check(all(v.imag==0 for v in map_matrix.values()))
            check(all(map_matrix[k]==direct_matrix[k] for k in set(direct_matrix)|set(map_matrix)),(odd,m))
            total+=len(states)
    print('Direct-column comparisons',total,'on a 3x3 torus')
if __name__=='__main__':
    odd()
    test([([(0,0,0,0),(0,1,1,0)],1),
          ([(0,0,0,0),(0,1,0,0),(0,0,1,0),(1,0,0,0)],1),
          ([(0,0,0,0),(0,1,0,0),(1,0,1,0),(1,1,0,1)],1),
          ([(0,0,0,0),(0,1,0,0),(0,0,1,0),(0,1,0,1),(1,0,0,0),(1,1,0,0)],1)])
