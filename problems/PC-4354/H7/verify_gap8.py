"""Exact integer and rational verification of the H7 gap certificate at U=8.
No imports from the search program. See STRONG.md for the analytic inputs.
"""
import json
from fractions import Fraction as Q
from math import comb
from pathlib import Path


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def positive(matrix):
    """Bareiss elimination. Each pivot is a positive leading minor."""
    n = len(matrix)
    need(all(matrix[i][j] == matrix[j][i] for i in range(n) for j in range(i)), "symmetry")
    previous = 1
    for k in range(n):
        pivot = matrix[k][k]
        need(pivot > 0, ("leading minor", n, k, pivot))
        for i in range(k+1, n):
            for j in range(k+1, n):
                num = pivot*matrix[i][j] - matrix[i][k]*matrix[k][j]
                matrix[i][j], rem = divmod(num, previous)
                need(rem == 0, "inexact elimination")
        previous = pivot


def plaquettes(cuts):
    # All 256 states. Order four spin-up sites first, then four spin-down.
    edges = [(0,1),(1,2),(2,3),(3,0)]
    tested = pivots = 0
    for up in range(5):
        for dn in range(5):
            basis = [i for i in range(256)
                     if (i & 15).bit_count() == up and (i >> 4).bit_count() == dn]
            index = {s: j for j,s in enumerate(basis)}
            n = len(basis)
            for a0, ar, ad, at, aa, ab, aj in cuts:
                # Operator is 16 times the unscaled linear form in the cut.
                mat = [[0]*n for i in range(n)]
                for j,s in enumerate(basis):
                    mat[j][j] += (16*a0 + 2*(ar+aj)*(up+dn)
                                  + 4*ad*((s & 15) & (s >> 4)).bit_count())
                for x,y in edges:
                    hops = [[] for i in range(n)]
                    for j,s in enumerate(basis):
                        for spin in [0,4]:
                            i,k = sorted([x+spin, y+spin])
                            if ((s>>i) ^ (s>>k)) & 1:
                                v = index[s ^ (1<<i) ^ (1<<k)]
                                sign = (-1)**((s >> (i+1)) & ((1 << (k-i-1))-1)).bit_count()
                                hops[j].append((v, sign))
                                spectator = ((s >> (i^4)) & 1) + ((s >> (k^4)) & 1)
                                mat[v][j] -= 4*sign*(at+(aa,0,ab)[spectator])
                    for j, first in enumerate(hops):
                        for mid, x1 in first:
                            for i, x2 in hops[mid]:
                                mat[i][j] -= aj*x1*x2
                positive(mat)
                tested += 1
                pivots += n
    print("plaquette cuts, blocks, positive leading minors", len(cuts), tested, pivots)


# Encode each affine form as a dictionary. The empty key represents 1.
def add(*terms):
    total = {}
    for scale, form in terms:
        for key, value in form.items():
            total[key] = total.get(key,0)+scale*value
    return {key: x for key,x in total.items() if x}


def unit(key):
    return {key: Q(1)}


one = unit("")
d = unit("double")
j1 = unit("bond")
r = Q(7,16)
h = 1-2*r
EVEN = Q(457,100)
ANY = Q(499,100)
D = 6
size = 2*D+2


def base(j):
    """Constant coefficient of T_j(epsilon/4) via square-lattice closed walks."""
    a,b = [1],[0,1]
    for _ in range(j):
        new = [0]+[2*x for x in b]
        for k,v in enumerate(a):
            new[k] -= v
        a,b = b,new
    return add((sum(Q(v*comb(i,i//2)**2,4**i) for i,v in enumerate(a) if i%2==0),one))


def seq(name, zeroth):
    return [zeroth]+[unit(name+str(i)) for i in range(1,size)]


def combine(*items):
    return [add(*[(x,arr[i]) for x,arr in items])
            for i in range(min(len(arr) for x,arr in items))]


def band(arr):
    # Multiply by epsilon, using 2 x T_j = T_{j+1} + T_{|j-1|}.
    return [add((2,arr[j+1]),(2,arr[abs(j-1)])) for j in range(len(arr)-1)]


def matrix(a,b,c):
    length = D+1
    rows = []
    for i in range(2*length):
        s,x = divmod(i,length)
        row = []
        for j in range(2*length):
            u,y = divmod(j,length)
            f = (a,b,c)[s+u]
            row.append(add((Q(1,2),f[x+y]),(Q(1,2),f[abs(x-y)])))
        rows.append(row)
    return rows


def conditions(lo,hi,cuts):
    mass = [base(j) for j in range(size)]
    n = seq("n",add((r,one)))
    ell = seq("l",d)
    z = seq("z",d)
    t,y,b = [band(arr)[0] for arr in [n,ell,z]]
    a = add((1,t),(-2,y),(1,b))
    w = seq("w",add((-2,y),(-8,d)))
    occupied = n,ell,z
    vacant = tuple(combine((x,mass),(-1,arr)) for x,arr in zip((1,r,r),occupied))
    for M in (occupied,vacant):
        for sign in [-1,1]:
            yield matrix(*(combine((1,arr),(Q(sign,4),band(arr))) for arr in M))

    # Remove at the lower endpoint gap-hi. Add at the lower endpoint lo.
    need(hi <= 4 or lo >= 4, "interval must not cross the eta threshold")
    gap = EVEN if hi <= 4 else ANY
    diff = add((-1,t),(8*r,one),(2,y))
    wp = [add((1,w[i]),(mass[i].get("",0),diff),
              (band(mass)[i].get("",0),j1)) for i in range(size-1)]
    for sign, (x,y1,v), last, cost in (
            (-1,occupied,w,gap-hi), (1,vacant,wp,lo)):
        first = combine((sign,band(x)),(8*sign,y1),(-cost,x))
        cross = combine((sign,band(y1)),(8*sign,v),(-cost,y1))
        yield matrix(first,cross,combine((1,last),(-cost,v)))
    yield [[d]]
    yield [[add((r,one),(-1,d))]]
    for x, offset in ((a,h),(b,0)):
        for s in (1,-1):
            yield [[add((2*offset,one),(2,d),(s,x))]]
    for cut in cuts:
        yield [[add(*[(Q(coeff,100000),form) for coeff,form in
                       zip(cut,[one,add((r,one)),d,t,a,b,j1],strict=True)])]]
    yield [[add((Q(162613,200000),one),(2,t),(8,d))]]


def gram_sum(mats, factors):
    total = {}
    for mat, rows in zip(mats, factors, strict=True):
        n = len(mat)
        need(len(rows)==n and all(len(row)==n and all(type(x) is int for x in row)
                                  for row in rows), "integer factor")
        for i in range(n):
            for j in range(i+1):
                w = (1 if i==j else 2)*sum(row[i]*row[j] for row in rows)
                for key, value in mat[i][j].items():
                    total[key] = total.get(key,0)+w*value
    return total


def verify():
    data = json.loads(Path(__file__).with_name("gap8.json").read_text("ascii"))
    need(data["degree"]==D and data["scale"]==10**12, "degree/scale")
    cuts = data["cuts"]
    need(len(cuts)==9 and all(len(c)==7 and all(type(i) is int for i in c)
                             for c in cuts), "plaquette list")
    plaquettes(cuts)
    end = Q(-10)
    margins = []
    for idx,(a,b,c,dn,factors) in enumerate(data["boxes"],1):
        need(all(type(i) is int for i in [a,b,c,dn]), "endpoints")
        lo,hi = Q(a,b),Q(c,dn)
        need(lo==end and lo<hi, "interval coverage")
        end=hi
        total=gram_sum(conditions(lo,hi,cuts),factors)
        constant=total.pop("")
        # Every independent coordinate has absolute value <= 200.
        margin=(-constant-200*sum(map(abs,total.values())))/data["scale"]**2
        need(margin>0, ("dual margin", idx, margin))
        margins.append(margin)
        print(idx, lo, hi, "margin floor x 10^12", int(margin*10**12))
    need(end==14 and len(margins)==27, "last endpoint/count")
    print("minimum margin floor x 10^12",int(min(margins)*10**12))
    print("PASS all intervals, D_q <=",ANY,"even q <=",EVEN,"two-particle gap <=",2*EVEN)


if __name__=="__main__":
    verify()
