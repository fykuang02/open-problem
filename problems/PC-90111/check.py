"""Exact symmetry quotient for the last five steps. No external libraries."""
from fractions import Fraction as F
from math import exp, log


def canonical(w):
    seen = {}
    out = []
    for move in w:
        if abs(move) not in seen:
            seen[abs(move)] = (len(seen)+1)*(1 if move>0 else -1)
        out.append(seen[abs(move)]*(1 if move>0 else -1))
    return tuple(out)


def norm(w):
    return sum(abs(w.count(i)-w.count(-i)) for i in set(map(abs,w)))


def legal(w):
    return all(a!=-b for a,b in zip(w,w[1:])) and norm(w)>0


def weight(w):
    if w[-1] == -w[-2] or not norm(w[-4:]):
        return F(0)
    short = norm(w[-3:])==1
    far = norm(w)==1
    first = norm(w[:3])==1
    return F(1,1+short)*F(1+first,1+first+far)


def rows(d):
    # Enumerate the words directly, including small dimensions.
    words = {()}
    for r in range(4):
        new = set()
        for w in words:
            m = min(d,1+len(set(map(abs,w))))
            for i in range(-m,m+1):
                if i != 0 and (not w or i!=-w[-1]):
                    new.add(canonical(w+(i,)))
        words = new
    states = sorted(w for w in words if legal(w))
    P, B = {},{}
    for w in states:
        k = len(set(map(abs,w)))
        B[w] = {}
        for direction in range(-k,k+1):
            if not direction:
                continue
            x = w+(direction,)
            cost = weight(x)
            if cost:
                v = canonical(x[1:])
                assert v in states
                B[w][v] = B[w].get(v,0)+cost
        if k<d:
            v = canonical(w[1:]+(k+1,))
            assert weight(w+(k+1,))==1
            P[w] = v
            B[w][v] = B[w].get(v,0)-2*k
    return states,P,B


def asymptotics():
    states,P,B = rows(5)
    assert all(P[P[P[P[w]]]]==(1,2,3,4) for w in states)
    first = {w:sum(B[w].values()) for w in states}
    root = (1,2,3,4)
    c0 = first[root]
    u = {w:sum(first[t]-c0 for t in (w,P[w],P[P[w]],P[P[P[w]]])) for w in states}
    assert all(u[w]-u[P[w]]==first[w]-c0 for w in states)
    c1 = sum(value*u[w] for w,value in B[root].items())
    print("states",len(states),"constant",c0,"1/D",c1)
    for w in B[root]:
        if u[w]:
            print(w,B[root][w],u[w])


def bracket(d):
    states,P,B = rows(d)
    D = 2*d
    M = {}
    for w in states:
        row = B[w].copy()
        if w in P:
            row[P[w]] = row.get(P[w],0)+D
        assert all(v>0 for v in row.values())
        M[w] = {k:(z*12).numerator for k,z in row.items()}
        assert all(z*12==M[w][k] for k,z in row.items())
    u = dict.fromkeys(states,1)
    for _ in range(48):
        y = {w:sum(u[v]*z for v,z in M[w].items()) for w in states}
        lo = min(F(y[w],12*u[w]) for w in states)
        hi = max(F(y[w],12*u[w]) for w in states)
        u = y
    assert hi-lo<F(1,10**10)
    cap = (hi.numerator*10**8//hi.denominator+1)
    assert hi<F(cap,10**8)
    b = cap/1e8
    print(d,len(states),"upper numerator",cap,"endpoint approx %.9g"%exp(b*log(b)-(b+1)*log(b-1)))


if __name__=="__main__":
    asymptotics()
    for d in (2,3,4,5,10,25,100):
        bracket(d)
