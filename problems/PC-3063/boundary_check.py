"""PC-3063 revision. Exact finite tests of the classical rules in the two Bell bases.

No external dependencies. Lifting the conditional bit flip to a rational unitary
on the Bell pair and reporter is tested separately by the original check.py.
"""
from collections import Counter, namedtuple
from itertools import product

# Tape and history tuples have an unused entry at index zero. Control payload x
# is q in R0,L1 and (q,old_symbol) in R1,L0. Marker positions are i and r.
V = namedtuple("V", "j c x tape i hist r bit")
states = ("s", "f", "z")      # running, just halted, dummy
symbols = ("D", 0, 1)         # left delimiter, binary cells
alphas = tuple(product(states, symbols))


def put(items, j, x):
    return items[:j] + (x,) + items[j+1:]


def rules(w, M, minus, variant="fixed"):
    """All outgoing rules. 'in_place' and 'weak_turn' are negative controls."""
    j, c, x, tape, i, hist, r, bit = w
    L = len(tape)-1
    after = "R1" if j < L else "L0"
    k = min(j+1, L)
    if c == "R0" and i != j and j < L:
        yield w._replace(j=j+1)
    if c == "R0" and i == j:
        a = (x, tape[j])
        q, b, v = M[a]
        if 1 <= j+v <= L:
            yield V(k, after, a, put(tape, j, b), j+v, hist, r, bit)
    if c == "R1" and i != j+M[x][2]:
        yield w._replace(j=k, c=after)
    if c == "L0" and j > 1 and r != j:
        yield w._replace(j=j-1)
    if c == "L0" and j < L and r == j and hist[j] is None:
        q = M[x][0]
        h = put(hist, j, x)
        if j > 1 or variant == "in_place":
            yield V(max(1, j-1), "L1", q, tape, i, h, j+1, bit)
        else:
            yield V(1, "R0", q, tape, i, h, 2, bit ^ (minus and q == "f"))
    if c == "L1" and 1 < j < L and r != j+1:
        yield w._replace(j=j-1)
    if c == "L1" and j == 1 and r != 1 and (r != 2 or variant != "fixed"):
        yield w._replace(c="R0", bit=bit ^ (minus and x == "f"))


def incoming(w, M, minus, variant="fixed"):
    """Generate predecessor candidates independently of the forward orbit.

    Only the head position and direction are inferred from that of the target.
    Try all source controls. Allow every possible pre-write symbol and both
    pre-turn reporter bits, even for sources never reached in the computation.
    Single-marker sectors make r=j imply the destination r[j+1] is free.
    """
    L = len(w.tape)-1
    right = w.c[0] == "R"
    outward = (right and w.j > 1) or (not right and w.j == L)
    cand = set()
    if outward:
        j = w.j-1 if right else L
        for a in alphas:
            cand.add(w._replace(j=j, c="R1", x=a))
        for q in states:
            cand.add(w._replace(j=j, c="R0", x=q))
            for b in symbols:
                cand.add(w._replace(j=j, c="R0", x=q, i=j, tape=put(w.tape,j,b)))
    else:
        j = 1 if right else w.j+1
        for bit in ((0, 1) if j == 1 else (w.bit,)):
            for q in states:
                cand.add(w._replace(j=j, c="L1", x=q, bit=bit))
            for a in alphas:
                cand.add(w._replace(j=j, c="L0", x=a, bit=bit))
                cand.add(w._replace(j=j, c="L0", x=a, bit=bit,
                                    hist=put(w.hist,j,None), r=j))
        if variant == "in_place" and w.j == 1 and not right:
            for a in alphas:
                cand.add(w._replace(c="L0", x=a, hist=put(w.hist,1,None), r=1))
    return [v for v in cand for target in rules(v,M,minus,variant) if target == w]


def machine(left, zero, one):
    # All two-symbol running-state tables with these left-delimiter constraints.
    M = {("s","D"): left, ("s",0): zero, ("s",1): one}
    for q, a in alphas:
        if q != "s":
            M[q,a] = ("z",a,0)
    return M


def initial(tape):
    return V(1,"R0","s",tape,1,(None,)*len(tape),1,0)


def sweep(M, tape, minus):
    L = len(tape)-1
    w = initial(tape)
    path = []
    while True:
        assert 1 <= w.j <= L
        assert incoming(w,M,minus) == path[-1:]
        path.append(w)
        assert len(path) <= 2*L*(L-1)+L+1
        edges = list(rules(w,M,minus))
        if not edges:
            break
        assert len(edges) == 1
        w = edges[0]
    # Direct simulation, independent of the sweep rules.
    a, i, q, done = tape, 1, "s", False
    for r in range(1,L):
        q,b,v = M[q,a[i]]
        a = put(a,i,b)
        i += v
        done |= q == "f"
        start = path[2*L*r]
        assert (start.j,start.c,start.x,start.tape,start.i,start.r) == (1,"R0",q,a,i,r+1)
        assert start.bit == int(minus and done)
    blocked = i == L and M[q,a[i]][2] == 1
    assert w.j == w.r == L and w.c == ("R0" if blocked else "L0")
    assert len(path) == 2*L*(L-1)+L+int(not blocked)
    assert len({(u.j,u.c[0],u.r) for u in path}) == len(path)
    # The diagonal B+ + B- within either sign path is n_1^head.
    d = [int(u.j == 1) for u in path]
    assert sum(d) == 2*L-1 and d[0]-d[1] == 1
    return len(path), blocked, int(minus and done)


def exercise():
    M = machine(("f","D",0),("s",0,0),("s",1,0))
    tape = (None,"D",0,0,0)
    for mode in ("in_place","weak_turn","fixed"):
        w = initial(tape)
        for _ in range(8):
            w, = rules(w,M,True,mode)
        ways = incoming(w,M,True,mode)
        print(mode, "round-1 target", w.j, w.c, "predecessors",
              sorted((u.j,u.c) for u in ways))
        assert len(ways) == (1 if mode == "fixed" else 2)
        if mode == "fixed":
            assert w.bit == 1
    print("L=4 stationary path: B+ + B- occupies 7/29 vertices")
    assert sweep(M,tape,True)[0] == 29
    moves = list(product(("s","f"), (0,1), (-1,0,1)))
    lefts = list(product(("s","f"), ("D",), (0,1)))
    tables = list(product(lefts,moves,moves))
    assert len(tables) == 576
    # Cover each table with both signs. Rotate the initial tape through test words.
    totals = Counter()
    for L in (2,3,4,5):
        for t,args in enumerate(tables):
            M = machine(*args)
            word = (None,"D") + tuple((t >> b) & 1 for b in range(L-1))
            for minus in (False,True):
                size,blocked,reported = sweep(M,word,minus)
                totals["paths"] += 1
                totals["vertices"] += size
                totals["blocked on outward turn"] += blocked
                totals["reports of minus sign"] += reported
    assert totals["blocked on outward turn"] and totals["reports of minus sign"]
    for key,count in totals.items():
        print(key,count)
    print("All finite predecessor, clock, report and selector tests passed.")


if __name__ == "__main__":
    exercise()
