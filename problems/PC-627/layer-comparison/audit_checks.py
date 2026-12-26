"""Independent exact checks of the marked components and the response matrix."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import prod

N = 4
V = range(N)
FULL = (1 << N) - 1
# Edges in a cycle, with their rational exponentials exp(K).
EDGES = [(0, 1, 5, 4), (1, 2, 7, 6), (2, 3, 9, 7), (3, 0, 6, 5)]


def require(ok, *context):
    if not ok:
        raise ArithmeticError(context)


def spin(domain, active, p, q):
    """Weights include the compensating factors 2*p*q on each internal bond."""
    out = []
    for s in product((-1, 1), repeat=N):
        w = prod(2*(u if s[i]==s[j] else v)**2 for i,j,u,v in EDGES
                 if domain >> i & 1 and domain >> j & 1)
        w *= prod(2*(p if s[i]>0 else q)**2 for i in V if active >> i & 1)
        out.append((s, w))
    norm = sum(w for s,w in out)

    def moment(*indices):
        return F(sum(w*prod(s[i] for i in indices) for s,w in out), norm)
    return F(norm, 1 << N), moment


def nonnegative_form(A):
    """Rational Schur elimination, including the zero-diagonal case."""
    while A:
        pivot = A[0][0]
        require(pivot >= 0, "negative pivot", pivot)
        if not pivot:
            require(not any(A[0]), "singular row")
            A = [row[1:] for row in A[1:]]
        else:
            A = [[A[i][j]-A[i][0]*A[0][j]/pivot for j in range(1, len(A))]
                 for i in range(1, len(A))]


def response(active, p, q):
    _, M = spin(FULL, active, p, q)
    C = [[M(i,j)-M(i)*M(j) for j in V] for i in V]
    for x in V:
        # Differentiate moments by one insertion, including the mean terms.
        D = [[M(i,j)*M(x)-M(i,j,x)+C[i][x]*M(j)+C[j][x]*M(i)
              for j in V] for i in V]
        for i in V:
            require(D[i][x] == 2*M(x)*C[i][x], "column")
        c = 2*M(x)/(1-M(x)**2)
        nonnegative_form([[D[i][j]-c*C[i][x]*C[x][j] for j in V] for i in V])


@lru_cache(None)
def unmarked(domain, active):
    """Return the pair sum and minus half the fourth cumulant on the remainder."""
    I = [i for i in V if active >> i & 1]
    _, M = spin(domain,0,1,1)
    Q = sum(M(i,j) for i,j in product(I,repeat=2))
    D = (3*Q**2 - sum(M(*ids) for ids in product(I, repeat=4)))*F(1,2)
    q2 = sum(sum(M(i,j) for j in I)**2 for i in I)
    bubble = sum(M(i,j)**2 for i,j in product(I,repeat=2))
    require(0 <= q2**2 <= 8*D*bubble, "one bubble")
    return Q,D


def current_law():
    law = {}
    for state in product(range(3),repeat=len(EDGES)):
        supp = parity = 0
        weight = 1
        for e,((i,j,p,q),k) in enumerate(zip(EDGES,state)):
            weight *= (2*p*q,p*p-q*q,(p-q)**2)[k]
            if k:
                supp |= 1 << e
            if k == 1:
                parity ^= (1 << i) ^ (1 << j)
        law[supp,parity] = law.get((supp,parity),0) + weight
    return law


@lru_cache(None)
def components(supp):
    part = [1 << i for i in V]
    for e,(i,j,p,q) in enumerate(EDGES):
        if supp >> e & 1:
            mask = part[i] | part[j]
            part = [mask if mask >> v & 1 else m for v,m in enumerate(part)]
    return tuple(sorted(set(part)))


def marked(active, p, q, law):
    # Exactly zero, all odd and all even marks at a site have weights
    # 2pq, p^2-q^2 and p^2+q^2 after normalization by 2pq.
    U, O, E = 2*p*q, p*p-q*q, p*p+q*q
    I = [i for i in V if active >> i & 1]
    n = len(I)
    norm, M = spin(FULL,active,p,q)
    variance = sum(M(i,j)-M(i)*M(j) for i,j in product(I,repeat=2))
    pairs = {}
    for (u,a),w in law.items():
        for (v,b),g in law.items():
            if (a|b) & ~active:
                continue
            key = components(u|v),a,b
            pairs[key] = pairs.get(key,0) + w*g
    total = two = both = Qavg = Davg = 0
    for (part,a,b),w in pairs.items():
        m = a.bit_count()+b.bit_count()
        mass = w*O**m*E**(2*n-m)
        total += mass
        remaining = {0: w}
        for comp in part:
            j = (comp & active).bit_count()
            r, s = (a & comp).bit_count(), (b & comp).bit_count()
            require(r % 2 == s % 2 == 0, "mark parity")
            Z = O**(r+s)*E**(2*j-r-s)
            empty = U**(2*j) if r+s == 0 else 0
            # In each colour: two marks at the same site, or one at each odd site.
            # Remove the h^2 factor from this exact coefficient.
            def f(k):
                return F(j,2) if k == 0 else int(k == 2)
            two += (mass//Z)*U**(2*j)*(f(r)*int(s==0)+f(s)*int(r==0))
            both += (mass//Z)*U**(2*j)*f(r)*f(s)
            updated = {}
            for mask,t in remaining.items():
                if empty:
                    updated[mask|comp] = t*empty
                if Z != empty:
                    updated[mask] = t*(Z-empty)
            remaining = updated
        require(sum(remaining.values()) == mass,"remainder mass")
        for mask,t in remaining.items():
            Q,D = unmarked(mask,mask & active)
            Qavg += t*Q
            Davg += t*D
    require(total == norm**2, "normalization")
    require(two == variance*total == Qavg, "two marks",active)
    require(both > 0 and 4*both == Davg and 2*both != Davg, "two of each",active)


if __name__ == "__main__":
    law = current_law()
    for p,q in ((8,7),(5,3)):
        for active in range(1,FULL+1):
            response(active,p,q)
            marked(active,p,q,law)
    print("PASS site-field matrix tests",2*FULL*N)
    print("PASS marked remainders",2*FULL,"and one-bubble tests",unmarked.cache_info().currsize)
