from math import comb
from fractions import Fraction as F
from itertools import permutations,product
from functools import lru_cache

# Matrices are dense for K, diagonal for each individual interaction insertion.
def mult(a,b):
    n=len(a)
    c=[[0]*n for _ in range(n)]
    for i,row in enumerate(a):
        for j,v in enumerate(row):
            if v:
                for k,y in enumerate(b[j]):
                    c[i][k]+=v*y
    return c

def solve(torus,t5,n):
    # K is five times the one-spin hopping matrix.
    K=[[0]*16 for _ in range(16)]
    edges=[]
    def idx(x,y): return 4*(x%4)+y%4
    for x,y in product(range(4),repeat=2):
        i=idx(x,y)
        for dx,dy,v in [(0,1,-5),(1,0,-5),(1,1,-t5),(1,-1,-t5)]:
            if x+dx==4 and not torus: continue
            j=idx(x+dx,y+dy)
            K[i][j]=K[j][i]=v
            if dx==0: edges.extend([(i,j,y%2),(j,i,y%2)])
    h=-1
    @lru_cache(None)
    def matrix(seq):
        if not seq:
            return [[int(i==j) for j in range(16)] for i in range(16)]
        q=seq[-1]
        if q==h: return mult(matrix(seq[:-1]),K)
        left=matrix(seq[:-1])
        return [[left[i][j] if j==q else 0 for j in range(16)] for i in range(16)]
    @lru_cache(None)
    def moment(seq):
        # 2 * unnormalized one-spin trace with a centered bilinear.
        m=len(seq)+1
        ans=[[0]*16 for _ in range(16)]
        for pi in permutations(range(m)):
            cyc=[]
            unused=set(range(m))
            while unused:
                u=min(unused)
                w=[]
                while u in unused:
                    unused.remove(u)
                    w.append(u)
                    u=pi[u]
                cyc.append(w)
            b=sum(i>j for i,j in enumerate(pi))
            a=m-b
            # Sign from permutation and reversed contractions. Extract x^n.
            coef=(-1)**(m-len(cyc)+b)*2*comb(16-m,n-a)
            if pi[0]==0:
                coef-=(-1)**(m-len(cyc)+b)*comb(17-m,n-a+1)
            for w in cyc[1:]:
                P=matrix(tuple(seq[v-1] for v in reversed(w)))
                coef*=sum(P[i][i] for i in range(16))
            if coef:
                P=matrix(tuple(seq[v-1] for v in reversed(cyc[0][1:])))
                for i,row in enumerate(ans):
                    for j in range(16): row[j]+=coef*P[j][i]
        return ans
    def contract(u,d,uniform=False):
        A=moment(tuple(u))
        B=moment(tuple(d))
        if uniform: return sum(A[i][k]*B[j][l] for i,j,r in edges for k,l,s in edges)
        return -2*sum(A[i][k]*B[j][l] for i,j,r in edges for k,l,s in edges if r!=s)
    def pure(m):
        return F(sum(comb(m,k)*contract([h]*k,[h]*(m-k)) for k in range(m+1)),5**m)
    mixed=0
    for site,left in product(range(16),range(3)):
        right=2-left
        for i,j in product(range(left+1),range(right+1)):
            up=[h]*i+[site]+[h]*j
            down=[h]*(left-i)+[site]+[h]*(right-j)
            mixed+=comb(left,i)*comb(right,j)*contract(up,down)
    norm=128*comb(16,n)**2
    s0=F(n*n+(16-n)**2,512)
    assert pure(0)==pure(1)==0
    a=pure(2)/norm/2/s0
    V1=sum(contract([s],[s],True) for s in range(16))
    d1=-8*(F(V1,norm)+F(n*n,64))/s0
    assert d1==-8*F(n*n,16)+8*F(n*(16-n),16*15)**2/16/s0
    b=-(pure(3)+8*F(mixed,25))/norm/6/s0-d1*a
    if n==8 and q==0:
        # At half filling in the bipartite case all odd hopping terms vanish.
        # Terms with zero hoppings vanish for the difference. The normalized
        # second denominator coefficient only needs its kinetic part for D4.
        mixed4=0
        for s1,s2 in product(range(16),repeat=2):
            for l in range(3):
                for r in range(3-l):
                    m=2-l-r
                    for i,j,z in product(range(l+1),range(m+1),range(r+1)):
                        up=[h]*i+[s1]+[h]*j+[s2]+[h]*z
                        down=[h]*(l-i)+[s1]+[h]*(m-j)+[s2]+[h]*(r-z)
                        mixed4+=comb(l,i)*comb(m,j)*comb(r,z)*contract(up,down)
        c4=(pure(4)+64*F(mixed4,25))/norm/24/s0
        zn=sum(comb(2,k)*contract([h]*k,[h]*(2-k),True) for k in range(3))
        # Include constant 1/4 in uniform structure factor.
        e2=F(2*n*(16-n),16*15)*sum(x*x for row in K for x in row)/25
        m2=(F(zn,25*norm)+e2/4)/2/s0
        print("boundary-sensitive quartic",c4,"minus",a,"times",m2)
        return a,b,c4-a*m2 # Third entry only used in the difference.
    return a,b

for n,q in [(7,-1),(7,1),(8,0)]:
    t=solve(True,q,n)
    c=solve(False,q,n)
    shift=tuple(b-a for a,b in zip(t,c))
    print(n,q,'torus a,b',*t[:2],'cylinder a,b',*c[:2],'shift',*shift)
    if n==8:
        assert shift==(0,0,F(-551936,658125))
    else:
        assert shift[0]==F(852,40625)
    k=4 if n==8 else 2
    from math import factorial
    assert 4*F(288**(k+1),factorial(k+1)*10**12)<abs(shift[k-2])
    print("near-origin sign certified")
