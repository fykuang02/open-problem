"""Exact six-orbital and bond joint-extension inequalities for H6.

No numerical solver. Uses the v1 six-orbital verifier for its original
observables and its integer lower bounds on Schur complements.
"""
from pathlib import Path
import sys
from itertools import product
from functools import lru_cache
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'submission'))
import verify_six as old
from walk_data import SC, SKEW, ALPHA, BETA, Z, REBASE, R2, T, WORDS, C, BOUND6, BOUND4

def require(ok):
    if not ok:
        raise ArithmeticError("Inconsistent local certificate")

def star_terms():
    # 8 S^(-1) (bound I - Z.O - REBASE*D - R2*R) S
    from alt.z_operators import residual
    terms=old.residual_terms(Z,BOUND6)+residual(ALPHA,BETA)
    def both(n,a,b):
        terms.extend([(n,a,b),(n,b,a)])
    both(-8*REBASE,old.shell(0),old.parity(0))
    for j in old.NEIGHBORS:
        for k in old.NEIGHBORS:
            if j==k:
                continue
            both(8*REBASE,old.bond(j,k),old.parity(j))
            both(-4*R2,old.product(old.parity(j),old.parity(k)),old.I)
            J=old.combine((1,old.hop(j,k)),(-1,old.hop(k,j)))
            terms.append((-16*R2,J,J))
    return terms

def add(*terms):
    return old.combine(*terms)
def mul(a,b):
    # sparse ordinary matrix product
    right={}
    for (k,j),v in b.items():
        right.setdefault(k,[]).append((j,v))
    ans={}
    for (i,k),u in a.items():
        for j,v in right.get(k,[]):
            ans[i,j]=ans.get((i,j),0)+u*v
    return {p:x for p,x in ans.items() if x}

def transpose(a):
    return {(j,i):v for (i,j),v in a.items()}

def one_spin(n,center,neighbor):
    # Each field is (annihilator, creator) after similarity S^(-1) O S.
    # Modes 2,3 on the bond are sqrt(3) times normalized. On the star
    # mode 5 is sqrt(20) times normalized. Others are normalized.
    I={(i,i):1 for i in range(1<<n)}
    def ladder(i):
        f={(m^(1<<i),m):(-1)**((m% (1<<i)).bit_count()) for m in range(1<<n) if (m>>i)&1}
        coeff=(20 if i==5 else 1) if n==6 else (3 if i>=2 else 1)
        return add((coeff,f)),transpose(f)
    def join(*terms):
        return tuple(add(*[(x,t[i]) for x,t in terms]) for i in range(2))
    def hop(u,v):
        return mul(u[1],v[0])
    def bond(u,v):
        return add((1,hop(u,v)),(1,hop(v,u)))
    def q(u):
        return add((1,I),(-2,hop(u,u)))
    def both(m):
        return [(1,m,I),(1,I,m)]
    a,b=ladder(center),ladder(neighbor)
    if n==6:
        U=join(*[(1,ladder(i)) for i in range(1,5)])
        w=ladder(5)
    else:
        U=join((1,b),(1,ladder(2+center)))
        V=join((1,a),(1,ladder(2+neighbor)))
        w=join((4,ladder(2+neighbor)))
    # The five word generators are all doubled, U=2v.
    items=dict(K=both(bond(a,U)),H=both(add((2,bond(a,b)))),
               Q=[(2,q(a),q(a))],X=[(2,q(b),q(b))],Y=both(bond(U,w)))
    C=join((1,U),(-1,b))
    if n==6:
        # Three times the part of the Hamiltonian assigned to the star.
        R=add((-3,bond(a,U)),(-1,bond(C,w)))
        items['G']=both(R)+[(6,q(ladder(j)),q(ladder(j))) for j in range(5)]
    if n==4:
        # Three times the bond term, D = normalized other neighbors of b.
        items['G']=both(bond(join((1,C),(-3,b)),ladder(2+neighbor)))
        # The spin-s field Y_a = a_s F_t + U_s Q_at. The parity prefix
        # of a down-spin annihilator cancels in every product below.
        def parts(a,U):
            F=add((2,hop(U,a)),(-2,hop(a,U)))
            return [(a,F,add((-1,F))),(U,q(a),q(a))]
        diff=[]
        for (u,_,A),(v,B,_) in product(parts(a,U),parts(b,V)):
            for sign,left,right in [(1,hop(u,v),mul(A,B)),(-1,mul(v[0],u[1]),mul(B,A))]:
                diff.extend([(sign,left,right),(sign,right,left)])
        # T = diff + diff^dagger, with the spin sum included in diff.
        items['diff']=diff
    return items

def assemble(items,up,down):
    index={(x,y):i for i,(x,y) in enumerate(product(up,down))}
    out={}
    for t,terms in items.items():
        mat={}
        for c,left,right in terms:
            L=[(i,j,x) for (i,j),x in left.items() if i in up]
            R=[(k,l,x) for (k,l),x in right.items() if k in down]
            for i,j,x in L:
                for k,l,y in R:
                    ij=(index[i,k],index[j,l])
                    mat[ij]=mat.get(ij,0)+c*x*y
        out[t]={key:value for key,value in mat.items() if value}
    return out

def word_sum(G,sign):
    # 48 times the word sum (sign +1 star, -1 bond) and commutators.
    # Taking Hermitian parts later turns [H,w] into [H,(w-w^dagger)/2].
    @lru_cache(maxsize=None)
    def build(s):
        if len(s)==1:
            return G[s]
        return mul(G[s[0]],build(s[1:]))
    out=add(*[(c*(1<<(4-len(s))),build(s)) for c,s in zip(C,WORDS)])
    skew=add(*[(c*(1<<(4-len(s))),build(s)) for c,s in zip(SC,SKEW)])
    out=add((3*sign,out),(1,mul(G['G'],skew)),(-1,mul(skew,G['G'])))
    build.cache_clear()
    return out

def check(n):
    states=[[m for m in range(1<<n) if m.bit_count()==k] for k in range(n+1)]
    if n==6:
        items=[one_spin(6,0,j) for j in range(1,5)]
        base=old.blocks(star_terms())
        def scale(m):return 20**(m>>5)
    else:
        items=[one_spin(4,0,1),one_spin(4,1,0)]
        def scale(m):return 3**((m>>2).bit_count())
    blocks=dim=0
    for i,up in enumerate(states):
        for j,down in enumerate(states):
            sq=[scale(x)*scale(y) for x,y in product(up,down)]
            size=len(sq)
            if n==6:
                # 384 S (bound I - local operators + avg W + avg commutators) S.
                sector,block=next(base)
                require(sector==(i,j))
                mat=[[48*t for t in row] for row in block]
            else:
                # 192 S (bound I - avg W + avg commutators - T*(diff+diff^dagger)) S.
                mat=[[0]*size for _ in sq]
                for k,s in enumerate(sq):mat[k][k]=192*BOUND4*s
            for op in items:
                G=assemble(op,up,down)
                W=word_sum(G,1 if n==6 else -1)
                if n==4:
                    W=add((1,W),(-96*T,G['diff']))
                for (x,y),val in W.items():
                    h=sq[x]*val
                    mat[x][y]+=h
                    mat[y][x]+=h
            require(all(mat[k][l]==mat[l][k] for k in range(size) for l in range(k)))
            old.check_block(mat,(n,i,j))
            blocks+=1
            dim+=size
    require(blocks==(n+1)**2 and dim==4**n)
    print('Passed',n,'orbitals,',blocks,'blocks,',dim,'integer pivots.',flush=True)

if __name__=='__main__':
    require(len(SC)==len(SKEW) and all(1<=len(w)<=4 and set(w)<=set("KHQX") for w in SKEW))
    require(len(C)==len(WORDS) and all(1<=len(w)<=4 and
          (set(w)<=set('KHQX') or (w.count('Y')==1 and set(w)<=set('KQY'))) for w in WORDS))
    require(all(type(t) is int for t in [*Z,*C,*SC,ALPHA,BETA,REBASE,R2,T,BOUND6,BOUND4]))
    check(4)
    check(6)
