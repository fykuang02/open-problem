from fractions import Fraction as F
from functools import lru_cache
from itertools import product
for L in range(4,22,2):
    for i in range(-32,0):
        r=F(i,32)
        direct=sum(r**(k+1)+r**(L-k+1) for k in range(L))
        wt=(1-r**L)*(1-r*r)
        assert direct==wt*r/(1-r)**2 and 4*direct>=-wt
print('signed layer sums and curvature constant verified')

# m_k via matching deletion recursion for C_4^2 and its lifted 4x8 cover.
def moments(w,h):
    nb=[]
    for y,x in product(range(h),range(w)):
        nb.append(sum(1<<(((y+j)%h)*w+(x+i)%w) for i,j in [(0,1),(0,-1),(1,0),(-1,0)]))
    @lru_cache(None)
    def count(G,k):
        if k==0:return 1
        if G.bit_count()<2*k:return 0
        b=G&-G
        H=G^b
        J=H&nb[b.bit_length()-1]
        v=count(H,k)
        while J:
            a=J&-J
            v+=count(H^a,k-1)
            J-=a
        return v
    n=w*h
    # Newton identities on the signed matching polynomial.
    c=[1,0,-count((1<<n)-1,1),0,count((1<<n)-1,2)]
    s=[n]
    for j in range(1,5):
        s.append(-j*c[j]-sum(c[k]*s[j-k] for k in range(1,j)))
    return [F(j,n) for j in s]
print('two-dimensional check of moment matching through degree 3')
a,b=moments(4,4),moments(4,8)
assert a[:4]==b[:4]
print(a,b)
