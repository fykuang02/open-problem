"""Exact U(N) plaquette upper bound. Standard Python, assertions enabled."""
from collections import defaultdict, deque
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb, isqrt
from pathlib import Path

if not __debug__:
    raise SystemExit("Do not use -O.")

origin = (0, 0, 0, 0)
P = (1, 2, -1, -2)
six = [(1,1,2,-1,-1,-2), (1,2,-1,3,-2,-3), (1,2,3,-1,-2,-3)]
scale = 10**9


def step(x, d):
    k = abs(d)-1
    return x[:k] + (x[k] + (1 if d > 0 else -1),) + x[k+1:]


def edge(x, d):
    return (x, d) if d > 0 else (step(x, d), -d)


def inverse(w):
    return tuple(-i for i in reversed(w))


def rows(loop, radius):
    # Adopt the BFS ordering of He (#15438, upper.md).
    frames, depth, pending, output = {}, {}, deque(), []
    pos = origin
    for k, d in enumerate(loop):
        assert pos not in frames
        frames[pos], depth[pos] = loop[:k], 0
        output.append((pos, d, loop[:k]))
        pending.append(pos)
        pos = step(pos, d)
    assert pos == origin
    fixed = {edge(x, d) for x, d, _ in output}
    candidates = {}
    while pending:
        x = pending.popleft()
        for d in (1,-1,2,-2,3,-3,4,-4):
            y = step(x, d)
            if y not in frames and depth[x] < radius:
                frames[y], depth[y] = frames[x]+(d,), depth[x]+1
                pending.append(y)
    for x, f in frames.items():
        for d in (1,-1,2,-2,3,-3,4,-4):
            e = edge(x, d)
            if e in fixed or step(x, d) not in frames:
                continue
            if e not in candidates or len(f) < len(candidates[e][2]):
                candidates[e] = x, d, f
    output += sorted(candidates.values(), key=lambda v: (len(v[2]), v[0], v[1]))
    if loop == P:
        # Extra weight slots are stored at the end but paired with the
        # same geometric link for the dependency ordering in the proof.
        spokes = [(x, d, inverse(P)+f) for x, d, f in output[4:] if depth[x] == 0]
        assert len(spokes) == 24
        output += spokes
    return output


@lru_cache(None)
def reduced(w):
    stack, x = [], origin
    for d in w:
        if stack and stack[-1][1] == -d:
            stack.pop()
        else:
            stack.append((x,d))
        x = step(x,d)
    assert x == origin
    while stack and stack[0][1] == -stack[-1][1]:
        stack = stack[1:-1]
    return tuple(stack)


def relabel(w):
    mapping, out = {}, []
    for d in w:
        if d not in mapping:
            t = len(mapping)//2 + 1
            mapping.update({d:t, -d:-t})
        out.append(mapping[d])
    return tuple(out)


def key(a, b):
    A, B = reduced(a), reduced(b)
    if len(A) > len(B):
        A, B = B, A
    v = tuple(d for _,d in B)
    if not A:
        assert len(v) == 4 and relabel(v) == P
        return (), P
    u = tuple(d for _,d in A)
    versions = []
    for i,(x,_) in enumerate(A):
        for j,(y,_) in enumerate(B):
            if x == y:
                r, s = u[i:]+u[:i], v[j:]+v[:j]
                for t in [relabel(r+s), relabel(inverse(r)+inverse(s))]:
                    versions.append((t[:len(r)], t[len(r):]))
    return min(versions)


def incident(e):
    x, d = e
    for j in range(1,5):
        if d != j:
            for y in [x, step(x,-j)]:
                yield y, min(j,d), max(j,d)


def tally(loop, values):
    data = rows(loop, 6 if loop == P else 3)
    assert len(data) == len(values) and sum(values[:len(loop)]) == scale
    order, faces, sites = {}, defaultdict(list), set()
    for i,(x,d,f) in enumerate(data):
        e = edge(x,d)
        if e in order:
            assert loop == P and i >= len(data)-24
            xx, dd, ff = data[order[e]]
            assert (x,d,f) == (xx,dd,inverse(P)+ff)
        else:
            order[e] = i
        y = origin
        for h in f:
            assert order[edge(y,h)] < order[e]
            y = step(y,h)
        assert y == x
        for face in incident(e):
            faces[face].append(i)

    total, counts = defaultdict(int), 0
    for (x,r,s), ids in faces.items():
        w = (r,s,-r,-s)
        y, offsets = x, {}
        for k,d in enumerate(w):
            sites.add(y)
            offsets[edge(y,d)] = k
            y = step(y,d)
        for i,j in combinations(ids,2):
            # Start the face at the first insertion, in the first link's
            # chosen orientation. Reverse-edge insertions occur after the link.
            y, d, f = data[i]
            z, h, g = data[j]
            a, b = offsets[edge(y,d)], offsets[edge(z,h)]
            if w[a] == d:
                path = w[a:]+w[:a]
            else:
                path = inverse(w[:a+1])+inverse(w[a+1:])
            assert path[0] == d
            index = ((b-a) if w[a] == d else (a-b))%4
            backwards = path[index] != h
            cut = index+backwards
            A = f + path[:cut] + inverse(g)
            B = g + path[cut:] + inverse(f)
            total[key(A,B)] += (-2 if backwards else 2)*values[i]*values[j]
            counts += 1
    spans = tuple(max(c)-min(c)+1 for c in zip(*sites))
    assert max(spans) <= 16
    print("rows, pairs, keys, spans", len(data), counts, len(total), spans)
    slope = 6*sum(v*v for v in values)+total.pop(((),P))
    return F(10*slope, scale**2), {k:F(10*v, scale**2) for k,v in total.items()}


def coarse(g,t):
    return sum(abs(x) for x in t.values())/2, g+sum(t.values())/2


def quadratic(bound, b):
    # Check the global quartic and slope in #15438 upper.md (U3)-(U5).
    p, q, h = F(1,4), F(3,32), 1-b*b
    j = b+p*h/2
    r = j/h
    assert q*(2-b) <= p/2
    H = [1-4*p*b-(p*p+2*q)*h, 2*p*q*h+2*b*(p*p+2*q)-2*p,
         p*p+2*q-4*b*p*q-q*q*h, 2*b*q*q-2*p*q, q*q]
    K = [-3*p/2+3*b*q-q*q*h/(2*p), 2*q+b*q*q/p, q*q/(2*p), 0, 0]
    D = [2*r*k+r*r*t for k,t in zip(K,H)]
    c = [sum((-1)**i*comb(l,i)*D[l]*(1-b)**(l-i)
             for l in range(i,5)) for i in range(5)]
    assert c[0] > 0 and 4*c[0]*c[2] > c[1]**2 and min(c[3:]) >= 0
    slope = 2*r*(1-2*p*b-q*h)+r*r*(2*b+2*p*h)
    const, lin = bound
    assert slope > lin > 0
    return j*j/h - const - lin*b


def sqrt_upper(x):
    return F(isqrt(x.numerator*10**24//x.denominator)+1, 10**12)


def refined(g, t, caps, rank):
    @lru_cache(None)
    def rms(w):
        rotations = {relabel(w[i:]+w[:i]) for i in range(len(w))}
        rotations.update(relabel(inverse(w[i:]+w[:i])) for i in range(len(w)))
        B = next((v for k,v in caps.items() if k in rotations), None)
        if B is None:
            counts, seen, x = defaultdict(int), set(), origin
            for d in w:
                e = edge(x,d)
                if e in seen:
                    return F(1)
                seen.add(e)
                for face in incident(e):
                    counts[face] += 1
                x = step(x,d)
            assert x == origin
            vertices = [v for v,_ in reduced(w)]
            assert max(max(c)-min(c)+3 for c in zip(*vertices)) <= 16
            B = F(10*(6*len(w)+sum(c*(c-1) for c in counts.values())),len(w)**2)
        loss = F(2,rank**2) if rank else 0  # None denotes the limiting bound.
        return min(F(1),sqrt_upper((B+loss)/(1+B)))
    const, slope = F(0), g
    for (a,b),v in t.items():
        if v < 0:
            const -= v/2
            slope += v/2
        else:
            const += v*rms(a)*rms(b)
    return const, slope


def main():
    weights = [list(map(int,r.split())) for r in
               Path(__file__).with_name('fork_weights.txt').read_text().splitlines()]
    assert len(weights) == 4
    b = F(".9753")
    caps = {}
    for loop, values in zip(six+[P],weights):
        g,t = tally(loop, values)
        const, slope = coarse(g,t)
        assert slope > 0
        caps[loop] = const+slope*b
        print("score ceiling times 10^9, floor", int(10**9*caps[loop]))
    initial = quadratic((const,slope),b)
    assert initial > F(".19")
    print("first square margin > 0.19 at 0.9753")
    print("minimum rank, upper bound, floor(10^9 times margin)")
    targets = [(3,974962), (4,974947), (6,974936), (8,974932),
               (10,974930), (12,974929), (16,974928), (32,974927)]
    for rank, cutoff in targets:
        price = refined(g,t,caps,rank)
        target = F(cutoff,10**6)
        margin = quadratic(price,target)
        assert margin > F(8,100000)
        print(rank, f"0.{cutoff:06d}", int(10**9*margin))
    assert quadratic(price,F(".974926")) < 0
    print("same rank-32 witness fails at 0.974926")
    # Reset just the 24 extra slots, keeping the other coefficients fixed.
    no_extra = weights[-1][:-24]+[0]*24
    g2,t2 = tally(P,no_extra)
    control = refined(g2,t2,caps,32)
    gap = quadratic(control,F(".974955"))
    assert gap < 0
    print("removing the 24 extra coefficients fails at 0.974955")

if __name__ == '__main__':
    main()
