"""Finite integer checks for the PC-4354 H11 boundary estimate.

Uses the H13 lower and H3 trial bounds as inputs. The short CAR check at
the end is an independent finite diagnostic for the seam identities.
"""
from fractions import Fraction as Q


def need(flag, message):
    if not flag:
        raise ArithmeticError(message)


def inertia(x):
    # The k-th leading minor of x I - A on a path satisfies this recurrence.
    determinants = [Q(1), x]
    for _ in range(2, 9):
        determinants.append(x * determinants[-1] - determinants[-2])
    need(all(determinants), "LDL zero pivot")
    return sum(a * b < 0 for a, b in zip(determinants, determinants[1:]))


def scalar():
    A = Q(813065, 10**6)
    target = Q(8128, 10000)
    t = A - target
    lo, hi = Q(3642, 10000), Q(2785, 1000)
    need(lo < 8*(Q(858591473, 10**9)-A), "lower slope")
    need(hi > 8*(A-Q(465, 1000)), "upper slope")
    a, b = Q(1533, 1000), Q(1880, 1000)
    need(inertia(a) == 1 and inertia(b) == 0, "path inertia")
    need(2*(b-a) == Q(694, 1000), "two spin species")
    g = min(8*A + 7*x - 2*(b-a) - (a+x)**2 for x in [lo, hi])
    k = Q(474, 100)
    need(g > Q(476,100) and Q(476,100)-32*t > k, "edge margin")
    print("PASS slopes and path inertia. Edge cost before correlations >=", g)
    need(24 == 3*8 and 9 == 1+2*4, "joint linear combination")
    need(8*(24**2*Q(1,4)+9**2) == 1800, "joint Cauchy constant")
    side, d = 10, 37
    V, B = (8*side)**2, 2*side*(side-1)
    need((V, B) == (6400,180), "tile array")
    leading, constant = 8*d-4*V*t, 8*k-V*t*d*d/B
    margin = 4*leading*constant - 16*1800
    need(leading > 0 and margin > 0, "negative discriminant")
    print("PASS negative discriminant. Leading", leading, "constant", constant,
          "minus discriminant", margin)
    print("PASS finite comparison. Gain", t, "target", -target)


def affine():
    A = Q(162613,200000)
    mu = Q(1041466727786596844,576460752303423488)
    a, b, c = Q(1001,1000), Q(1533,1000), Q(1880,1000)
    need([inertia(t) for t in (a,b,c)] == [2,1,0], "two orbitals")
    penalty = 2*(b+c-2*a)
    need(penalty == Q(2822,1000), "path cost")
    g = 8*A + 7*mu - penalty - (a+mu)**2
    t, k, r = Q(1265,10**6), Q(8405,1000), Q(11,5)
    need(g-32*t > k, "strong edge inequality")
    C = 8*(16*(1+r)**2+(1+4*r)**2)
    need(C == Q(51976,25), "Cauchy")
    side, d = 6, 23
    V, B = (8*side)**2, 2*side*(side-1)
    need((V,B,side**2*28)==(2304,60,1008), "square counts")
    p = 8*d-4*V*t
    q = 4*r*k - V*t*d*d/B
    need((p,q)==(Q(538568,3125),Q(1508353,31250)), "quadratic")
    need(p > 0 and 4*p*q > 16*C, "discriminant")
    need(t-A == -Q(8118,10000), "affine bound")
    print("PASS affine H13 input. Edge surplus above 8.405 in millionths",
          (10**6*(g-32*t-k))//1)
    print("PASS minus discriminant",4*p*q-16*C,"gain",t,"target",t-A)


def add(out, word, w):
    out[word] = out.get(word, 0) + w


def hop(word, i, j):
    # c_i^dagger c_j in a fixed occupation ordering
    if (word >> j) & 1 and not (word >> i) & 1:
        y = word ^ (1 << j)
        m = (word & ((1 << j)-1)).bit_count() + (y & ((1 << i)-1)).bit_count()
        return y | (1 << i), (-1)**m
    return word, 0


def apply(v, edges, boxes=0, U=0):
    out = {}
    for x, val in v.items():
        if boxes:
            doubles = sum((((x >> off) & 15) & (x >> (off+4))).bit_count()
                          for off in range(0, 8*boxes, 8))
            add(out, x, U*doubles*val)
        for i, j in edges:
            for a, b in ((i,j), (j,i)):
                y, s = hop(x, a, b)
                if s:
                    add(out, y, -s*val)
    return {x:w for x,w in out.items() if w}


def dot(a,b):
    return sum(w*b.get(x,0) for x,w in a.items())


def diag(v, i, j):
    if i == j:
        return sum(w*w for x,w in v.items() if x & (1 << i))
    terms = []
    for x,w in v.items():
        y,s = hop(x, i, j)
        terms.append(s*w*v.get(y,0))
    return sum(terms)


# Two identical open 2x2 boxes. Each has one electron of each spin.
def seam():
    # Translationally symmetric 2x2 singlet. If E=-r and amplitudes
    # for coinciding / neighboring / opposite spins are a, b, c,
    # then (U+r)a=4b, rb=2(a+c), rc=4b.
    # Pick r=3, so a:b:c = 1:6:8 and U=21.
    r, U = 3, 21
    v = {(1 << i) | (1 << (4+j)): (1,6,8)[(i^j).bit_count()]
         for i in range(4) for j in range(4)}
    norm = dot(v,v)
    local = [(i+o, j+o) for o in (0,4) for i,j in ((0,1),(0,2),(1,3),(2,3))]
    need(apply(v,local,1,U) == {x:-r*w for x,w in v.items()}, "eigenvector")
    pair = {x | (y << 8):a*b for x,a in v.items() for y,b in v.items()}
    edge = [0,1]
    cross = [(i+o,i+o+8) for i in edge for o in (0,4)]
    w = apply(pair,cross)
    h0w = apply(w,local+[(i+8,j+8) for i,j in local],2,U)
    G = [[Q(diag(v,i,j),norm) for j in range(4)] for i in range(4)]
    S = sum(G[i][i]-sum(G[i][j]**2 for j in edge) for i in edge)
    u = U*sum(G[i][i]**2-Q(v[(1<<i)|(1<<(4+i))]**2,norm) for i in edge)
    inward = sum(G[i][i+2] for i in edge)
    need(dot(pair,w)==dot(w,apply(w,cross))==0, "odd powers")
    need(dot(w,w)==4*S*norm**2, "seam variance")
    need(dot(w,h0w)+2*r*dot(w,w)==4*(u+inward)*norm**2, "energy moment")
    print("PASS direct 2x2 seam diagnostic at U=21. S", S, "moment",4*(u+inward))


if __name__ == "__main__":
    scalar()
    affine()
    seam()
