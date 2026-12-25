"""Independent checks of square charges and suffix iteration. Run with python -B."""

from functools import cache
from itertools import product, combinations, permutations
from pathlib import Path
from fractions import Fraction
from math import ceil
import json
import sys
import numpy as np

if not __debug__:
    raise SystemExit("Run without optimization")
folder = Path(__file__).resolve().parents[2] / "certificate" / "lower"
sys.path.insert(0, str(folder))
import direct
import transfer

Q = json.loads((folder / "witness.json").read_text())
costs = json.loads((folder / "costs.json").read_text())
assert all(type(x) == int and abs(x) <= 5*10**10 for x in Q.values())
assert len(costs) == 1024 and all(type(x) == int and x > 0 for x in costs)
D = (1,-1,2,-2,3,-3)


def images(a):
    for b in D:
        for c in D:
            if len({abs(a),abs(b),abs(c)}) == 3:
                yield dict(zip((a,-a,b,-b,c,-c),"012345"))


@cache
def key(a,b,S,A=None):
    return min((f[b] if b else "")+"".join(sorted(f[x] for x in S))+
               ("" if A is None else "_"+ "".join(sorted(f[x] for x in A))) for f in images(a))


def g(a,b,S):
    return Q["g"+key(a,b,S)]


def h(x,y,z):
    # Three consecutive forward steps, test straight links and net distance.
    if x == y == z:
        return "S"
    if x == y or y == z:
        return "A"
    if x == -z:
        return "U"
    if x == z:
        return "Z"
    return "T"


def ordinary(a,S,A):
    if a in A:
        b, = A-{a}
        return Q["p"+key(a,b,S-A)]
    return Q["c"+key(a,0,S-{a})]


def corner(a,b,S,A):
    x,y = key(a,b,S,A),key(b,a,S,A)
    if x == y:
        return 0
    return Q["f"+min(x,y)] * (1 if x>y else -1)


def charges():
    slack = [[],[],[],[]]
    for i,L in enumerate(costs):
        digits = [(i//4**k)%4 for k in range(4,-1,-1)]
        S,T = frozenset([1]),frozenset([-1])
        for a,m in zip((-1,2,3,-2,-3), digits):
            if m in (1,3):
                S |= {a}
            if m in (2,3):
                T |= {1 if a==-1 else a}
        for X,Y in product(combinations(S,2),combinations(T,2)):
            A,B = frozenset(X),frozenset(Y)
            if (1 in A) != (-1 in B):
                continue
            z = ordinary(1,S,A)+ordinary(-1,T,B)
            if 1 in A:
                a, = A - {1}
                b, = B - {-1}
                z += Q["h"+h(-a,1,b)]
            for j in (S&T)-{1,-1}:
                z += corner(1,j,S,A)+corner(-1,j,T,B)
                z += Q["q%d%d" % (1 in A, (j in A)+(j in B))]
            slack[int(1 not in A)].append(L-z)
    for word in range(15):
        m = [int(x) for x in format(word,"04b")]
        slack[2].append(sum(Q["q%d%d"%(m[i], m[(i+1)%4]+m[(i+3)%4])] for i in range(4)))
    for a,b in permutations(D,2):
        for marks in product(range(3),repeat=4):
            marked = dict(zip(set(D)-{a,b},marks))
            past = frozenset(x for x in marked if marked[x]==1)
            future = frozenset(x for x in marked if marked[x]==2)
            A = frozenset({a,b})
            S = A|past|future
            value = 2*sum(ordinary(j,S,A) for j in S) + g(a,b,past)+g(b,a,future)
            slack[3].append(value-2*Q["gamma"])
    assert [len(x) for x in slack] == [6400,6400,15,2430]
    assert [min(x) for x in slack] == [38,40,8,156]
    print("local minima", [min(x) for x in slack],flush=True)


def exp_ceiling(s):
    # Separate implementation. Sum through order 16, enclose the entire
    # remainder by twice the absolute value of the next term.
    z = Fraction(s,10**12)
    assert abs(z) < Fraction(1,8)
    value = term = Fraction(1)
    for i in range(1,17):
        term *= z/i
        value += term
    tail = 2*abs(term*z/17)
    a,b = (ceil((value+t)*10**9) for t in (-tail,tail))
    assert a == b
    return a


def all_weights():
    wt = direct.weights(Q)
    exact = {}
    for m in range(1,64):
        if m & 2:
            continue
        past = frozenset(-v for i,v in enumerate(D) if (i!=1 and (m//2**i)%2==0))
        for i,d in enumerate(D):
            if (m//2**i)%2:
                for j,k in enumerate("SAUTZ"):
                    z = g(1,-d,past)-Q["gamma"]-Q["h"+k]
                    exact[m,i,j] = exp_ceiling(z)
                    assert wt[m,i,j] == exact[m,i,j]
    assert np.all(wt[63] == 10**9)
    print("exp ceilings", len(exact), min(exact.values()), max(exact.values()), flush=True)
    return exact,wt


def canonical(s):
    M = {}
    for x in s:
        if x not in M:
            M[x] = len(M)//2+1
            M[-x] = -M[x]
    return tuple(M[x] for x in s)


def destination(seq,d,R):
    steps = (d,) + seq
    displacement = [0,0,0]
    end = 0
    for i,e in enumerate(steps,1):
        displacement[abs(e)-1] += 1 if e>0 else -1
        if not any(displacement):
            return None
        if i+sum(map(abs,displacement)) <= R:
            end = i
    assert 1 <= end < R
    tau = h(*(-x for x in reversed(steps[:3]))) if len(steps)>=3 else "Z"
    return canonical(steps[:end]),"SAUTZ".index(tau)


def check_graph(R, wt, exact):
    E,n = transfer.build(R,50000,17)
    states = [()]
    labels = {():0}
    arcs = 0
    for i,s in enumerate(states):
        for l,d in enumerate(D):
            dst = destination(s,d,R)
            if dst is None:
                assert E[i,l] == -1
            else:
                w,j = dst
                if w not in labels:
                    labels[w] = len(states)
                    states.append(w)
                assert int(E[i,l]) == 5*labels[w]+j
                arcs += 1
    assert arcs == n and len(E) == len(states)
    print("labelled transitions", R, len(states), n, flush=True)
    v = [1 if i%3==0 else (10**9 if i%3==1 else (i*60451067)%10**9+1) for i in range(len(E))]
    val = direct.evaluate(E, np.array(v,dtype=np.int64),wt,int(wt.max()))
    shortcuts = 0
    for i,row in enumerate(E.tolist()):
        choices = {j:divmod(k,5) for j,k in enumerate(row) if k>=0}
        if not i:
            assert len(choices)==6
            expected = sum(v[a] for a,b in choices.values())*10**9
        else:
            vals = []
            for k in range(len(choices)+1):
                for mask in combinations(choices,k):
                    m = sum(2**l for l in mask)
                    vals.append(sum(v[choices[l][0]]*exact[m,l,choices[l][1]] for l in mask))
            expected = max(vals)
            shortcuts += int(expected != vals[-1])
        assert expected == int(val[i])
    print("all subset maxima agreed", R, "proper subset wins", shortcuts, flush=True)


if __name__ == "__main__":
    charges()
    exact,wt = all_weights()
    for R in (6,8,10,12):
        check_graph(R,wt,exact)
