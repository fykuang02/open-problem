from itertools import product
# Check a zero-sum insertion and locality on small rings.
def indicator(x, j, k):
    def peak(i):
        a = x[i % len(x)]
        return a > max(0, x[(i-1) % len(x)], x[(i+1) % len(x)])
    return peak(j) and peak(j+k) and not any(peak(j+i) for i in range(1,k))

for k in range(2,7):
    h = [0, 5*k] + [-4*i for i in range(1,k)] + [5*k, 0]
    h.append(-sum(h))
    assert sum(h)==0
    a = [sum(h[:j+1]) for j in range(len(h))]
    assert [v-a[i-1] for i,v in enumerate(a)]==h
    for x in product((-1,1),repeat=len(h)):
        y = [i+j for i,j in zip(h,x)]
        assert indicator(y,1,k)
    print('spacing', k, 'corner inputs tested', 2**len(h))

from fractions import Fraction as F
def K(x):
    return [2*a-x[i-1]-x[(i+1)%len(x)] for i,a in enumerate(x)]
e, d = F(1,10), F(1,5)
h = [0,2,-3,1,0,0,0]
for j in range(11):
    t = F(j,10)
    w = [t*t*(t-1)*q for q in h]
    dw = [(3*t*t-2*t)*q for q in h]
    U = [x+e*y for x,y in zip(dw,K(w))]
    V = [-d*x for x in K(w)]
    assert [-d*x for x in K(dw)] == [-z for z in K([d*x+e*y for x,y in zip(U,V)])]
    assert sum(U) == sum(V) == 0
    if j in (0,10):
        assert U == [t*x for x in h] and not any(V)
print("Unforced equation and endpoint translations passed.")
