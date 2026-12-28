"""Finite checks for the cut maps and the two ensembles, standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, exp, log, sqrt

colors = range(3)


def clean(v):
    return {w: a for w, a in v.items() if a}


def cap(v, i):
    out = defaultdict(int)
    for w, a in v.items():
        if w[i] == w[i + 1]:
            out[w[:i] + w[i + 2:]] += a
    return clean(out)


def cup(v, i):
    return {w[:i] + (c, c) + w[i:]: a
            for w, a in v.items() for c in colors}


@lru_cache(None)
def rho(n):
    return 1 / (3 - rho(n-1)) if n else F(0)


def project(v, i, n):
    if n <= 1:
        return v
    x = project(v, i, n-1)
    k = i+n-2
    y = project(cup(cap(x, k), k), i, n-1)
    out = defaultdict(int, x)
    for w, val in y.items():
        out[w] -= rho(n-1)*val
    return clean(out)


def split(v, a, b):
    return project(project(v, 0, a), a, b)


def check_contractions():
    count = 0
    for a, b in product(range(1, 4), repeat=2):
        i = a-1
        for word in product(colors, repeat=a+b-2):
            x = split({word: F(1)}, a-1, b-1)
            lhs = cap(split(cup(x, i), a, b), i)
            rhs = defaultdict(int)
            for w, val in x.items():
                rhs[w] += (3-rho(a-1)-rho(b-1))*val
            if a > 1 and b > 1:
                y = split(cup(cap(x, i-1), i-1), a-1, b-1)
                for w, val in y.items():
                    rhs[w] += rho(a-1)*rho(b-1)*val
            assert lhs == clean(rhs)
            count += 1
    print("Exact cut identity, projected basis vectors:", count)


@lru_cache(None)
def sig2(a, b, k):
    # Squared singular value at n = a+b-2k.
    if k == 0:
        return F(0)
    return (3-rho(a-1)-rho(b-1)
            + rho(a-1)*rho(b-1)*sig2(a-1, b-1, k-1))


def check_ratios():
    r = (3-sqrt(5))/2
    C = exp(3*r*r/((3-2*r)*(1-r*r)))
    assert 1+C < 1+sqrt(2)
    peak = F(1)
    for a, b in product(range(1, 17), repeat=2):
        for k in range(1, min(a, b)+1):
            for e in range(1, k+1):
                ratio = F(1)
                for j in range(e):
                    ratio *= sig2(a-j, b-j, k-j)/sig2(a-j, b-j, e-j)
                peak = max(peak, ratio)
    assert peak < C
    print(f"Max squared one-sided ratio through a,b=16: {float(peak):.9f}")
    print(f"C={C:.9f}, alpha={1+C:.9f}, lambda={1+sqrt(2):.9f}")


def D(h, a):
    j = (h-a)//2
    return comb(h, j) - (comb(h, j-1) if j else 0)


def empty(word):
    stack = []
    for c in word:
        if stack and stack[-1] == c:
            stack.pop()
        else:
            stack.append(c)
    return not stack


def check_restricted_edge(w):
    T = [F(0)]
    for k in range(1, 31):
        n = 2*k
        T.append(w[k]-w[k-1]+(rho(n-1)*rho(n-2))**2*T[-1])
        if n <= 6:
            # Z = diag(1,-1,0), then multiply its quadratic trace by 3/2.
            z = (1, -1, 0)
            direct = F(0)
            rank = F(0)
            for word in product(colors, repeat=n):
                if not empty(word):
                    continue
                col = project({word: F(1)}, 0, n)
                rank += col.get(word, 0)
                direct += sum(z[word[0]]*z[v[0]]*a*a for v, a in col.items())
            assert rank == w[k] and F(3, 2)*direct == T[k]
            print(f"Restricted trace n={n} rank={rank} T={T[k]}")
        if k in (1, 2, 3, 4, 5, 30):
            M = sum(D(n, 2*j)*w[j] for j in range(k+1))
            bound = F(0)
            for j in range(1, k+1):
                m = 2*j
                low = D(n-1, m-1)
                high = D(n-1, m+1) if m < n else 0
                bound += (low-rho(m)*rho(m+1)*high)**2*T[j]/D(n, m)
            print(f"L={n:2d} edge Mazur={float(bound/M):.10f}")
    r = (3-sqrt(5))/2
    x = 1/sqrt(2)
    y = (1+sqrt(2))**(-2)
    limit = ((1+x)/2-r*r*(1-x)/2)**2*(1-y)/(1-r**4*y)
    print(f"Limiting edge Mazur={limit:.10f}")


def check_counts():
    # Number of walks from root to one specified vertex at each radius.
    walks = [[1]]
    for h in range(1, 61):
        old = walks[-1]+[0, 0]
        walks.append([3*old[1]]+[old[j-1]+2*old[j+1] for j in range(1, h+1)])
    w = []
    for h in range(31):
        w.append(walks[2*h][0]-sum(D(2*h, 2*i)*v for i, v in enumerate(w)))
    assert w[:6] == [1, 2, 7, 29, 130, 611]
    check_restricted_edge(w)
    for h in range(1, 31):
        M = walks[2*h][0]
        labs = range(h % 2, h+1, 2)
        fusion = sum(D(h, a)*D(h, b)*sum(w[abs(a-b)//2:(a+b)//2+1])
                     for a, b in product(labs, repeat=2))
        radial = Counter({0: 1})
        radial.update({j: 3*2**(j-1) for j in range(1, h+1)})
        assert M == fusion == sum(radial[j]*v*v for j, v in enumerate(walks[h]))
        if h in (5, 10, 30):
            purity = F(2*sum(radial[j]*v**3 for j, v in enumerate(walks[h])), M*(M+1))
            print(f"h={h:2d}, dim K={M}, Haar purity={float(purity):.10g}")


def move(w, i):
    a, b, c = w[i:i+3]
    if a == b:
        t = c, a, a
    elif b == c:
        t = b, b, a
    else:
        return w
    return w[:i]+t+w[i+3:]


def check_transport():
    seen = 0
    for w in product(colors, repeat=7):
        v = w
        for i in range(5):
            v = move(v, i)
        assert (w[0] == w[1]) == (v[-1] == v[-2])
        if w[0] == w[1]:
            assert v == w[2:]+w[:2]
        for i in reversed(range(5)):
            v = move(v, i)
        assert v == w
        seen += 1
    print("Pair transport checked on words:", seen)


if __name__ == "__main__":
    check_contractions()
    check_ratios()
    check_counts()
    check_transport()
    p = (2-sqrt(2))/4
    cap_entropy = -2*(p*log(p)+(1-p)*log(1-p))
    print(f"TL upper={cap_entropy:.10f}, PF mean={log(sqrt(8)):.10f}")
