"""Exact check for 5*d_k in the ring of fifth roots of unity."""
from itertools import product

def add(*a):
    return tuple(sum(t) for t in zip(*a))

def mult(*a):
    v = (1,0,0,0,0)
    for w in a:
        v = tuple(sum(v[i]*w[(k-i)%5] for i in range(5)) for k in range(5))
    return v

def e(k,v=1):
    return tuple(v*int(i==k%5) for i in range(5))

def same(x,y):
    return len(set(a-b for a,b in zip(x,y)))==1

def M(k,l):
    return mult(c[l],add(*(mult(c[p],c[k-p],add(e(0),e(p*l,-1)),add(e(0),e((k-p)*l,-1))) for p in range(5))))

sqrt5 = add(e(0),e(1,2),e(-1,2))
assert same(mult(sqrt5,sqrt5),e(0,5))
lists=[]
for a,b in [(3,1),(-2,-1)]:
    c=[add(e(0,a),mult(sqrt5,e(0,b)),e(k),e(-k)) for k in range(5)]
    lists.append(c)
    for k,l in product(range(1,5),repeat=2):
        assert same(M(k,l),M(l,k))
    print("gamma coefficients",a,b, "16 mixed terms vanish")
assert all(same(lists[0][k],mult(e(0,-1),lists[1][2*k%5])) for k in range(1,5))
print("Nonconstant Fourier coefficients exchange and negate")
