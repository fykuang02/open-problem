"""Exact thermodynamic current moments for PXP. Python 3.10+ and SymPy."""
from collections import defaultdict
import sympy as sp

# Site i is bit i. Both word endpoints stay fixed by each local matrix.
def flip(w, i):
    return w ^ (1 << i) if not (w & (5 << (i-1))) else None

def current():
    a = defaultdict(int)
    for w in range(16):
        if w & (w >> 1):
            continue
        for i,j,d in [(2,1,1),(1,2,-1)]:
            u = flip(w,i)
            if u is not None and (v := flip(u,j)) is not None:
                a[v,w] += d
    return {k:v for k,v in a.items() if v}

def advance(a,L):
    def extend(x):
        return [0] if x else [0,1]
    b = defaultdict(int)
    for (v,w),c in a.items():
        assert not ((v^w) & (1 | (1<<(L-1))))
        for left in extend(w & 1):
            for right in extend(w>>(L-1)):
                extra = left | (right << (L+1))
                y,x = (v<<1) | extra, (w<<1) | extra
                for i in range(1,L+1):
                    z = flip(y,i)
                    if z is not None:
                        b[z,x] += c
                    z = flip(x,i)
                    if z is not None:
                        b[y,z] -= c
    return {k:v for k,v in b.items() if v}

phi = (1+sp.sqrt(5))/2
def overlap(a,L,q):
    # Sum A^* T^q A by contracting equal transitions on the overlap.
    mask = (1<<(L-q))-1
    left = defaultdict(lambda:[0,0])
    right = defaultdict(lambda:[0,0])
    for (v,w),c in a.items():
        assert v!=w
        if not ((v^w)>> (L-q)):
            right[v&mask,w&mask][1-(w>>(L-1))] += c
        if not ((v^w)&((1<<q)-1)):
            left[v>>q,w>>q][1-(w&1)] += c
    t0 = t1 = 0
    for k in left.keys() & right.keys():
        a0,a1 = left[k]
        b0,b1 = right[k]
        t0 += a0*b0+a1*b1
        t1 += a0*b1+a1*b0+a1*b1
    return (t0+t1*phi) * (phi-1)**(L+q-1)/(1+phi**2)

def exact(x):
    return sp.radsimp(sp.expand(x)).expand()

def main(d=3):
    chi = exact(2/(1+phi**2))
    print("chi =",chi)
    a,L,m = current(),4,[]
    for r in range(2*d+1):
        z = exact(sum((2 if q else 1)*overlap(a,L,q) for q in range(L)))
        m.append(z)
        print("r =",r,"words =",L,"entries =",len(a),"m[2r] =",z)
        if r<2*d:
            a,L = advance(a,L),L+2
    assert exact(m[0]-2/((1+phi**2)*phi)) == 0
    last = None
    for n in range(d+1):
        z = m[0]
        if n:
            b = sp.Matrix(m[1:n+1])
            G = sp.Matrix(n,n,lambda i,j:m[i+j+2])
            assert all(exact(G[:k,:k].det())>0 for k in range(1,n+1))
            c = (G.inv()*b).applyfunc(exact)
            assert (G*c-b).applyfunc(exact).is_zero_matrix
            z = exact(z - b.dot(c))
        v2 = exact(z/chi)
        assert v2>0 and (last is None or last>v2)
        last = v2
        print("order",n,"v^2 =",v2,"v =",sp.N(sp.sqrt(v2),12),
              "Abel bound =",sp.N(1/(2*sp.sqrt(v2)),12))
    print("spectral bound =",sp.N(2/(3*sp.pi*sp.sqrt(last)),12))

if __name__=='__main__':
    main()
