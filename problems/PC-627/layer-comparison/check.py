"""Exact checks for the layer and field comparison notes. Python 3.10+, SymPy."""
from fractions import Fraction as F
from itertools import product, combinations, combinations_with_replacement
import sympy as sp


def verify(ok, *where):
    if not ok:
        raise ArithmeticError(where)


def cells():
    a, b, c, d, e, t, z, x, y, r, s = sp.symbols('a b c d e t z x y r s', real=True)
    # The untwisted necessary condition at zero frequency.
    mat = sp.Matrix([[(b-a)*(4*c-a)-a*b, -a*b],
                     [-a*b, (b-a)*(b-4*d)-a*b]])
    k = (2+1/e)*a
    verify(sp.cancel(mat.det().subs(c, a*(1+e)/2)
                     - 2*a*e*(b-a)*(b*b-(k+4*d)*b+2*k*d)) == 0, 'untwisted')
    # Twisted matrix in cell.md. Treat b*sin(phi), sin(theta) as r,s.
    C = sp.I*sp.Matrix([[-r, s], [-s, -r]])
    L = sp.diag(x-z, x+z, y-z, y+z)
    L[:2, 2:] = C
    L[2:, :2] = C.H
    det = sp.expand(L.det(method="berkowitz"))
    reduced = (x*y-r*r-s*s+z*z)**2-z*z*(x+y)**2+4*z*z*s*s
    verify(sp.expand(det-reduced) == 0, 'block determinant')
    X = sp.Symbol('X')
    h = 1-e**2
    block = sp.expand(det).subs({r**2:b*b*t*(1-t/4), s**2:X, z**2:e*e*(1-X)})
    block = block.subs({x:e+(b/2-d)*t, y:e+4*b-2-(b/2+d)*t})
    desired = (h*X-d*t*(d*t+2*e))**2 + 4*d*d*t*t*(h-2*e*d*t)
    residual = (block-desired).subs({b:(1/e+1-e)/2, d:(h*h-e*e)/(8*e*h)})
    verify(sp.cancel(residual) == 0, 'boundary sum of squares')
    # Exact finite example and below-threshold negative control.
    def form(N, twist, bval):
        mat = sp.zeros(2*N*N)
        def edge(j, l, cost):
            mat[j, j] += cost
            mat[l, l] += cost
            mat[j, l] -= cost
            mat[l, j] -= cost
        def image(i,j):
            u,r = divmod(i % (2*N), 2)
            return u*2*N + 2*(j % N) + (r ^ (twist*(u % 2)))
        for i,j in product(range(2*N),range(N)):
            w = image(i,j)
            edge(w,image(i+1,j),-16)
            edge(w,image(i,j+1),-16)
            u,v = divmod(w,2*N)
            edge(w,((u+1)%N)*2*N+v,9)
            edge(w,u*2*N+(v+1)%(2*N),bval)
        verify(mat*sp.ones(mat.rows,1) == sp.zeros(mat.rows,1), 'row sum')
        # One principal minor on the quotient by constants suffices via congruence.
        return mat[1:,1:]
    def pos(m):
        # Exact Schur pivots, no floating-point eigenvalues.
        while m.rows:
            if m[0,0] == 0:
                raise ArithmeticError("singular pivot in quotient")
            if m[0,0] < 0:
                return False
            m = m[1:,1:] - m[1:,:1]*m[:1,1:]/m[0,0]
        return True
    verify(pos(form(4,1,73)), 'twisted quotient')
    verify(not pos(form(4,1,48)), 'reduced vertical coupling')
    verify(not pos(form(4,0,73)), 'wrong map')
    print('PASS cell determinants, twisted quotient and two negative controls')


def spin():
    # A 4 by 2 periodic layer, counting both forward bonds in the short direction.
    # The two models use exp(K)=u^k with integer k and u=33/32.
    states = list(product((-1,1),repeat=8))
    total = [sum(s) for s in states]
    def edges(B):
        m,n,c,d = (2,4,9,73) if B else (4,2,16,16)
        return [(x*n+y,v,k) for x,y in product(range(m),range(n))
                for v,k in [(((x+1)%m)*n+y,c),(x*n+(y+1)%n,d)]]
    def weights(B, field):
        return [33**(2*k) * 32**(2*(8*(82+field)-k)) for k in
                (sum(w for a,b,w in edges(B) if s[a]==s[b])
                 + field*(8+sum(s))//2 for s in states)]
    # Relative weights use the squared alignment ratio, with field w as above.
    def averages(B):
        left, right = weights(B,2), weights(B,7)
        tally = [0]*6
        zcost = [33**(26*n)*32**(26*(8-n)) for n in range(9)]
        for i,(a,u) in enumerate(zip(states,left)):
            for j,(b,v) in enumerate(zip(states,right)):
                k = sum(x==y for x,y in zip(a,b))
                w = u*v*zcost[k]
                x,y = total[i], total[j]
                for l,insert in enumerate((1,x,y,x*x,x*y,y*y)):
                    tally[l] += insert*w
        return [F(z,tally[0]) for z in tally[1:]]
    A,B = averages(False),averages(True)
    verify(all(x<=y for x,y in zip(A,B)), 'two-layer comparison')
    for alt in [False,True]:
        w = weights(alt,3)
        def mean(g):
            return F(sum(v*g(s,k) for v,s,k in zip(w,states,total)), sum(w))
        m = mean(lambda s,k:s[0])
        chi = mean(lambda s,k:s[0]*k)-8*m*m
        neg = []
        for j in range(8):
            raw = mean(lambda s,k:s[0]*s[j])
            neg.append(2*m*chi - mean(lambda s,k:s[0]*s[j]*k) + raw*8*m)
        verify(neg[0]==2*m*chi>0, 'derivative diagonal')
        n1,n2 = (2,4) if alt else (4,2)
        cos = [1,0,-1,0]
        for i,j in product(range(n1),range(n2)):
            value = sum(v*cos[(4*i*(x//n2)//n1+4*j*(x%n2)//n2)%4]
                        for x,v in enumerate(neg))
            verify(value>=0,'covariance response',alt,i,j)
    print('PASS 65536 spin pairs per model, five layer moments and 16 response eigenvalues')


def walsh():
    dot = lambda i,j: (i&j).bit_count() & 1
    Q = lambda i: int(i==3)
    J = lambda i: (i>>1) | ((i&1)<<1)
    count = 0
    for a,b,c,d in product(range(2),repeat=4):
        for u,v,r,i in product(range(4),repeat=4):
            f = lambda p: a*Q(p)+dot(u,p)+c
            g = lambda p: b*Q(p)+dot(v,p)+d
            actual = sum((-1)**(Q(i)+dot(i,p)+f(p)+g(p^r)) for p in range(4))
            lam=u^v
            phase=dot(v^(b*lam),r)+c+d+Q(lam)
            if a==b:
                predicted=4*(-1)**phase if i==(lam^(b*J(r))) else 0
            else:
                predicted=2*(-1)**(phase+dot(J(lam),i)+b*dot(i,r))
            verify(actual==predicted,'Walsh')
            count+=1
    print('PASS Walsh entries',count)


def colours():
    def comp(root, painted, use):
        vs={root}
        while True:
            size=len(vs)
            for (i,j),k in painted:
                if k in use and (i in vs or j in vs):
                    vs.update([i,j])
            if len(vs)==size:
                return vs
    nodes=range(4)
    seen=positive=0
    for n in range(5):
        for edges in combinations_with_replacement(combinations(nodes,2),n):
            groups={}
            for ink in product(nodes,repeat=n):
                key=[0]*4
                painted=list(zip(edges,ink))
                for (i,j),k in painted:
                    key[k]^=(1<<i)^(1<<j)
                groups.setdefault(tuple(key),[]).append(painted)
            for marks in combinations_with_replacement(nodes,4):
                bd=0
                for i in marks:
                    bd^=1<<i
                L=len(groups.get((bd,0,0,0),[]))
                if not L:
                    continue
                R,T,S,D=[],[],[],[]
                for k in range(1,4):
                    el=list(marks)
                    second=el.pop(k)
                    start=el.pop(0)
                    pair=(1<<start)^(1<<second)
                    pool=groups.get((pair,bd^pair,0,0),[])
                    R.append(len(pool))
                    T.append(sum(set(marks)<=comp(start,job,{0,1}) for job in pool))
                    Y=[len(comp(start,job,{0,2}) & comp(el[0],job,{1,3})) for job in pool]
                    S.append(sum(Y))
                    D.append(sum(y*y for y in Y))
                verify(len(set(T))==len(set(S))==1,'switches')
                verify(L==sum(R)-2*T[0] and L*L<=sum(z*z for z in R),'sign inequality')
                for i,j in combinations(range(3),2):
                    verify(S[0]**2<=T[0]*(D[i]+D[j]),'common visits')
                seen+=1
                positive+=T[0]>0
    print('PASS four-colour counts',seen,'connected',positive)


if __name__=='__main__':
    cells()
    spin()
    walsh()
    colours()
