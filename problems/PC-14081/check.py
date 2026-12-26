"""Exact finite checks of signed Haar transfer and first returns."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product

P = list(permutations(range(3)))
I, C = P[0], (1, 2, 0)
def d(b, c):
    return max(0, sum(x != y for x, y in zip(b, c)) - 1)
def length(b):
    return d(I, b)
def J(b, c, p):
    if b == c:
        return F(b == p)
    if d(b, c) == 1:
        return K if p in (b, c) else F(0)
    return w0 if p in (b, c) else (w1 if d(b, p) == 1 else w2)
def tilted(b, c, p):
    return J(b, c, p) * q**(length(b)+length(c)-2*length(p))
def W(p):
    return [1, q, q**3][length(p)]
def ring(x):
    return (1+x)/(1-x)**3
for n in (4096, 4225, 10000):
    q = F(n)
    K = q/(q*q+1)
    den = (q*q+1)*(q**4-4)
    w0, w1, w2 = (v/den for v in [q**4-2*q*q-2, q*q*(q*q-1), -2*(q*q-1)])
    for b, c in product(P, repeat=2):
        for t in P:
            assert sum(J(b,c,p)*q**(6-2*d(p,t)) for p in P) == q**(6-d(b,t)-d(t,c))
        assert sum(tilted(b,c,p) for p in P) == 1
        fw = sum(abs(tilted(b,c,p))*W(p) for p in P)
        x,y = sorted((length(b), length(c)))
        top = (1 if b == c else 4/q if (x,y)==(0,1) else
               4/q**3 if x==0 else 4/q**2 if x!=y else 36/q**2)
        assert fw*fw <= top*W(b)*W(c)
        if b != c and ((c == C and length(b) != 1) or length(c) == 1):
            def cost(p):
                if c == C:
                    return W(p) if length(p)==2 and p!=C else 1
                return 1 if p==c else W(p)
            z = sum(abs(tilted(b,c,p))*cost(p) for p in P)
            top = (4 if b==I else 64/q) if c==C else [1,16/q,4/q][length(b)]
            assert z*z <= top*W(b)
    g0 = q*q*K*K
    x = F(1,16)/g0
    assert 128*(ring(x)-1)/(x*g0) < 1024
    print(n, "Gram, signed columns, core bounds, geometric sum OK")

# Build the full five-step kernel and decompose it into first exits
# to runs followed by the scalar half-line first passage generating series.
a = F(2,3)
N = 5
def step(word):
    opts = [[(p,v) for p in P if (v:=tilted(b,c,p))]
            for b,c in zip((I,)+word, word+(C,))]
    for tup in product(*opts):
        v, s = a, []
        for p,u in tup:
            s.append(p)
            v *= u
        while s and s[0]==I:
            s.pop(0)
        while s and s[-1]==C:
            s.pop()
        # a times the transfer at z=q/sqrt(a), including the
        # endpoint gauge before trimming a nonempty word.
        shift = sum(length(p) for p,u in tup) - sum(map(length,word)) - 1
        yield tuple(s), v*a**shift
def passage(r, t):
    if not r:
        return F(t==0)
    if t<r:
        return F(0)
    return K*K*((q*q+a*a/q**2)*passage(r,t-1)
                + a*(passage(r-1,t-1)+passage(r+1,t-1)))
def isexit(word):
    return not word or (length(word[0])==1 and len(set(word))==1)
def advance(states):
    nxt = defaultdict(F)
    for s,u in states.items():
        for t,v in step(s):
            nxt[t] += v*u
    return nxt
full = excursion = {():F(1)}
H, first = [F(1)], [F(0)]*(N+1)
for j in range(1, N+1):
    full = advance(full)
    excursion = advance(excursion)
    for s in list(excursion):
        if isexit(s):
            v = excursion.pop(s)
            for k in range(j, N+1):
                first[k] += v*passage(len(s),k-j)
    H.append(sum(first[k]*H[j-k] for k in range(1,j+1)))
    assert H[-1] == full[()]
    print("layer", j, "words", len(full), "exact renewal OK")
